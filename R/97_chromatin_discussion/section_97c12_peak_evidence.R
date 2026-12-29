# 97_chromatin_discussion/section_97c12_peak_evidence.R
# How many H3K27me3 increases become new peak overlaps, and could the pilot measure occupancy?
# Unit    One adult H2AK119ub gain summit or one 260522 antibody with two controls.
# Inputs  29a3 eligibility, 29r13 adult count models and 29r18 site panel, 28ab pilot enrichments and 23co correction.
# Outputs 97_chromatin_discussion/tables/{peak_evidence.tsv.gz,peak_tally.tsv,pilot_libraries.tsv,pilot_gate.tsv}.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c12_peak_evidence.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

folder <- "29_raw/tables/precision"
summits <- as.data.frame(readRDS("29_polycomb/tables/eligibility/summits.rds"))
models <- readRDS(file.path(folder,"raw_adult_change.rds"))
panel <- as.data.frame(readRDS(file.path(folder,"raw_adult_site_map30.rds")))
threshold <- .05
gate <- 2

# 1. Start with the broader active set. A positive date-adjusted
# edgeR change passes at BH FDR < 0.05. The denominator includes
# the windows excluded by the 15-fragment pooled-count rule.
keep <- vapply(models,function(x) with(x$qc,mode=="map30" & population=="active" &
                      scale=="depth" & model=="date" & filter=="pooled"),TRUE)
stopifnot(sum(keep)==1L)
fit <- models[[which(keep)]]
print(fit$design)
tested <- as.data.frame(fit$table) %>% select(landmark,logFC,PValue)
tested$q <- p.adjust(tested$PValue,method="BH",n=nrow(panel))
sites <- panel %>% select(landmark,chrom,center,ctrl_total,mut_total,below) %>%
   left_join(tested,by="landmark",relationship="one-to-one") %>%
   mutate(fitted=ctrl_total+mut_total>=15,more=fitted & logFC>0 & q<threshold)
stopifnot(all(sites$fitted==is.finite(sites$q)),!anyNA(sites$more),
          setequal(sites$landmark[!sites$fitted],fit$excluded))
print(count(sites,fitted,more))

# 2. Select the reported sites from the valid H2AK119ub summit
# list. Exclude any control H3K27me3 peak. Each flank needs at least
# 28 of 40 clean tiles. Check whether the point itself now lies in
# a mutant peak, distinct from the count test over 4,001 bp.
eligible <- summits %>% filter(clean,clear4k,direction=="gain",epi_ac,!epi_me3,
        left>=28,right>=28,ncg>0,pc_present,rna_present) %>%
  transmute(landmark,chrom,center,peak_start=start,peak_end=end,new=epi_me3_mut)
key <- c("landmark","chrom","center")
unmatched <- anti_join(eligible,sites,by=key)
if (nrow(unmatched)) { print(unmatched[1,]);stop("Missing active site") }
results <- inner_join(eligible,sites,by=key,relationship="one-to-one")
tally <- count(results,fitted,more,new,name="summits")
print(tally)
print(filter(results,new,!more))
write_precise(results,file.path(out,"peak_evidence.tsv.gz"))
write_precise(tally,file.path(out,"peak_tally.tsv"))

# 3. The pilot's unit of quality control was an antibody. Both
# controls needed twofold enrichment over territory in each of
# two reference classes. The rule excluded the mutant tracks too
# when that control check failed. There was no mutant contrast.
pilot <- function(path,version) {
  reads <- read.delim(file.path(path,"enrichment.tsv"))
  roster <- read.delim(file.path(path,"libraries.tsv"),colClasses=c(preparation="character"))
  reads %>% select(library,antibody,genotype,me3_only,bivalent) %>%
    left_join(select(roster,library,preparation),by="library",relationship="one-to-one") %>%
    mutate(version=version,control_check=ifelse(genotype=="ctrl",me3_only>=gate & bivalent>=gate,NA))
}
libraries <- bind_rows(pilot("28_prc2/tables","reported"),
                       pilot("23_peak_coordinates/tables/28_prc2","workbook"))
stopifnot(!anyNA(libraries$preparation))
antibodies <- libraries %>% group_by(version,preparation,antibody) %>%
  summarise(tracks=n(),controls=sum(genotype=="ctrl"),
            min_ctrl_me3_only=min(me3_only[genotype=="ctrl"]),
            min_ctrl_bivalent=min(bivalent[genotype=="ctrl"]),
            pass=all(control_check[genotype=="ctrl"]),.groups="drop") %>%
  mutate(retained=ifelse(pass,tracks,0L))
print(antibodies)
print(filter(antibodies,preparation=="260522") %>% group_by(version) %>%
      summarise(passed=sum(pass),total=n(),retained_tracks=sum(retained),tracks=sum(tracks)))
write_precise(libraries,file.path(out,"pilot_libraries.tsv"))
write_precise(antibodies,file.path(out,"pilot_gate.tsv"))
cat("Saved per-site decisions, overlap counts and pilot antibody decisions in",out,"\n")
