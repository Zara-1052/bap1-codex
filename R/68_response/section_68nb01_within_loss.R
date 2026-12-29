# 68_response/section_68nb01_within_loss.R
# Is a local DNA response larger where a normal strand matches the biochemical preference?
# Unit: one CpG in a selected 500 bp tile, with four reference runs and 16 evoC pools.
# Inputs: 68ns02 tail sites, 53d scores, 01 pool identities and 68nm07 group levels.
# Outputs: tables/response_example.tsv.gz, response_pools.tsv, response_eligibility.tsv and regional_effects.tsv.
# Working directory: research/R
# Rscript 68_response/section_68nb01_within_loss.R

suppressPackageStartupMessages(library(dplyr))
source("68_response/response_data.R")
d <- tail_sites()
profile <- read_preferences()
pools <- dna_pools()
dir.create(response_tables,recursive=TRUE,showWarnings=FALSE)
selected_group <- "gain_both"
key <- "11"
chr <- 14L
levels <- data.table::fread("68_amount/tables/levels.tsv",data.table=FALSE)

# 1. Establish the regional departure. These are mutant minus
# control percentages at the same set of nanopore-supported CpGs.
regional <- levels %>% filter(group %in% c("stable",response_sets)) %>%
    filter((sample %in% c("P12_control","adult_control") & outcome=="T") |
          (sample=="mice" & outcome %in% c("T","H")) |
          (sample=="adult_mutant_minus_adult_control" & outcome %in% c("T","H","M","share_weighted"))) %>%
    select(group,tiles_min,tiles_max,sample,outcome,value,lo,hi)
print(filter(regional,sample=="adult_mutant_minus_adult_control",outcome=="T"))
write_precise(regional,file.path(response_tables,"regional_effects.tsv"))
assignments <- bind_rows(lapply(age_screens,function(k) {
   roles <- age_roles(as.integer(substr(k,1,1)),as.integer(substr(k,2,2)),pools)
   data.frame(split=k,pools,screen=1:16 %in% roles$screen,estimate=1:16 %in% roles$test)
}))
write_precise(assignments,file.path(response_tables,"response_pools.tsv"))

# 2. The original prediction was a *larger* mutant deficit at
# a higher A alignment. Inspect one window without using its mean
# to predict the deviations of its sites. Score differences use a
# fixed biochemical scale over every possible 8-mer.
eligible <- d$masks[,paste(selected_group,key,sep="_")]
idx <- which(eligible & d$chrom==chr)
ext <- external_scores(d,idx,profile)
table <- site_table(d,idx,key,ext)
i <- idx[1]
print(d$raw[i,,,])
print(d$lab[i,,])
print(assignments[assignments$split==key,])
example <- data.frame(site=idx,chr=d$chrom[idx],pos=d$pos[idx],tile=d$start[idx],word=profile$words[d$words[idx]+1],
      table,check.names=FALSE)
print(filter(example,tile==d$start[i]) %>% select(pos,word,A_align,TET_align,total_adult_F,total_adult_M))
write_precise(example,file.path(response_tables,"response_example.tsv.gz"))

# 3. Count exclusions for every split and group before any model fit.
strict <- strict_sites(d,profile)
support <- list()
for (group in response_sets) for (k in age_screens) {
  eligible <- d$masks[,paste(group,k,sep="_")]
  high <- which(eligible & strict)
  paired <- retained_pairs(high,d$region)
  support[[length(support)+1L]] <- data.frame(group,split=k,primary=sum(eligible),strict_sites=length(high),
      singleton_removed=length(high)-length(paired),strict_paired=length(paired))
}
coverage <- bind_rows(support)
print(filter(coverage,group==selected_group))
write_precise(coverage,file.path(response_tables,"response_eligibility.tsv"))
cat("Saved the per-site example and all group counts in",response_tables,"\n")
