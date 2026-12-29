# 54_biochemical_review/section_54b09b_linked_controls.R
# Could incomplete sequence coverage or unequal flanks change the DNMT3A comparison?
# Unit    One reconstructed molecule, one sequence and its partner, or one fitted assay.
# Inputs  54e04–07 paired reads, reaction controls, observed profiles and model fits.
# Outputs tables/linked_pairs.tsv, flank_bases.tsv, octamer_support.tsv.gz, trial_agreement.tsv and assay_models.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b09b_linked_controls.R

suppressPackageStartupMessages(library(dplyr))
source("54_enzyme_controls/enzyme_inputs.R")
tables <- "54_biochemical_review/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
samples <- c("dukatz_r1","dukatz_r2","dukatz_control")
records <- readRDS(file.path(enzyme_tables,"hairpin/reads.rds"))
calls <- read_control("hairpin/palindrome_changes.tsv")
flank <- read_control("balanced/flank_qc.tsv")
profile <- read_control("balanced/profiles.tsv")
diagnostics <- read_control("balanced/diagnostics.tsv")
fits <- read_control("balanced/fits.tsv")

# 1. Among molecules with exactly one protected side, look for the
# DNMT3A-preferred strand. The gap itself uses all linked pairs, including
# those with two protected sides or neither side protected.
linked <- calls %>%
  filter(group %in% c("strong_A","aligned","opposed")) %>%
  mutate(discordant=first_only+other_only,
         favored_percent=100*first_only/discordant,
         gap=100*(first_only-other_only)/n) %>%
  select(file,n_match,group,n,first_only,other_only,both,neither,
         discordant,favored_percent,gap)
stopifnot(with(linked,all(discordant+both+neither==n)))
print(filter(linked,n_match==10L,group=="strong_A"))

# 2. Count the left half's original bases before orientation by score.
# The target C and G at positions 11 and 12 do not enter these counts.
# A strict 22-mer repeated twice loses both instances in the unique analysis.
outside <- function(name) {
  d <- records[[name]]$kept
  x <- d$original[d$n_max==10L]
  bases <- paste0(substr(x,1,10),substr(x,13,22))
  counts <- table(factor(strsplit(paste0(bases,collapse=""),"",fixed=TRUE)[[1]],levels=alphabet))
  stopifnot(sum(counts)==20L*length(x))
  data.frame(file=name,reads=length(x),repeated=sum(duplicated(x)|duplicated(x,fromLast=TRUE)),
             A=counts[["A"]],C=counts[["C"]],G=counts[["G"]],T=counts[["T"]])
}
flank_bases <- bind_rows(lapply(samples,outside)) %>%
  left_join(diagnostics,by="file",relationship="one-to-one")
print(flank_bases)
flank_check <- flank %>%
  mutate(denominator_change=reads-published_reads,
         left_change=left_C-published_C,right_change=right_C-published_C,
         left_matches=denominator_change==0 & left_change==0,
         right_matches=denominator_change==0 & right_change==0)
print(filter(flank_check,flank==10))
cat("Matching count and denominator on either side for",
    sum(flank_check$left_matches|flank_check$right_matches),"of",nrow(flank_check),"choices\n")

# 3. The plan called for a complete 8-mer table. The stored profile has
# rows only for observed words. Restore the missing combinations for
# inspection, preserving an NA fraction on each unobserved half.
words <- contexts(3L)
grid <- expand.grid(file=samples,word=words,stringsAsFactors=FALSE)
observed <- filter(profile,bases==8L) %>% select(file,word,n,left,right)
opposite <- observed %>% transmute(file,rc=word,n_rc=n,right_rc=right)
unavailable <- anti_join(grid,observed,by=c("file","word"))
support <- grid %>% mutate(rc=reverse_word(word)) %>%
  left_join(observed,by=c("file","word"),relationship="one-to-one") %>%
  left_join(opposite,by=c("file","rc"),relationship="one-to-one") %>%
  mutate(status=case_when(
       is.na(n) & is.na(n_rc) ~ "neither observed",
       is.na(n) ~ "word absent",
       is.na(n_rc) ~ "partner absent",
       TRUE ~ "both observed"),
       probability=.5*(left/n+right_rc/n_rc))
print(table(support$file,support$status))
print(head(unavailable))
stopifnot(nrow(support)==3L*4096L,all(is.na(support$probability)==(support$status!="both observed")))

# 4. For six-base words, every partner is observed. A correlation on
# single orientations can differ from the one on signed differences.
six <- readRDS(file.path(enzyme_tables,"balanced/full_scores.rds"))
probability <- as.matrix(six[samples])
other <- match(six$rc,six$word)
signed <- probability-probability[other,]
trials <- expand.grid(first=samples,second=samples,stringsAsFactors=FALSE)
indices <- cbind(match(trials$first,samples),match(trials$second,samples))
trials$level <- cor(probability)[indices]
trials$difference <- cor(signed)[indices]
print(trials)

# 5. Balance each orientation, ask how much the result moves without
# repeated 22-mers, then test whether either read half alone agrees.
# A positive D1 coefficient is possible in these DNMT3A reactions.
reference <- filter(fits,scope=="all") %>% select(file,n=rows,original_gap=strong_A_gap_pp)
models <- fits %>%
  left_join(reference,by="file",relationship="many-to-one") %>%
  mutate(removed=n-rows,gap_change_pp=strong_A_gap_pp-original_gap)
print(filter(models,scope %in% c("balanced","no_repeated_22mer")) %>%
        select(file,scope,rows,n_design_rows,removed,D1,strong_A_gap_pp,gap_change_pp))
write_precise(linked,file.path(tables,"linked_pairs.tsv"))
write_precise(flank_bases,file.path(tables,"flank_bases.tsv"))
write_precise(flank_check,file.path(tables,"published_counts.tsv"))
write_precise(support,file.path(tables,"octamer_support.tsv.gz"))
write_precise(trials,file.path(tables,"trial_agreement.tsv"))
write_precise(models,file.path(tables,"assay_models.tsv"))
cat("Saved",nrow(support),"assay-by-word records in",tables,"\n")
