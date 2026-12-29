# 54_tissue/section_54k_protection_slopes.R
# Does a strand's apparent protection track an independent in vitro score?
# Unit: a pUC19 CG-strand position or a dyad observed in both directions.
# Inputs: 54j plasmid counts, connected 50d Ferguson controls, 53d scores,
# the pUC19 sequence and its reverse complement.
# Outputs: 54_tissue/tables/gu_positive_*.tsv.gz and gu_spike_slopes_*.tsv
# Working directory: research/R
# Rscript 54_tissue/section_54k_protection_slopes.R

suppressPackageStartupMessages(library(dplyr))
source("54_tissue/control_placements.R")
source("54_tissue/plasmid_scores.R")
source("shared/precision.R")
tables <- "54_tissue/tables"
lab_file <- "50_assay_controls/connected/tables/em_control_calls.tsv.gz"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
ref <- control_reference(file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa"))
scores <- readRDS("53_sequence/tables/profiles.rds")
panels <- c("prefix","quarter","late","final")
keys <- c("material","genotype","run","rep")
data.table::setDTthreads(1L)

# 1. In the Ferguson data apply the wider margin around the suspect
# segment. Retain both genotypes, each in its own library. The Gu main
# result uses the full control, with its mask sensitivity in 54j.
lab <- data.table::fread(lab_file,data.table=FALSE)
stopifnot(all(table(lab$sample)==346L))
included <- lab %>% filter(!between(dyad,216,328)) %>%
   transmute(pos0,reverse=as.integer(strand=="R"),dyad,kept=m,opportunities=coverage,
         material="Ferguson",genotype,run=sample,rep=as.integer(substring(sample,nchar(sample))))
reference <- score_plasmid(included,ref,scores)

# 2. Inspect one WT neuronal library on the full set. The scale of
# TM is that of the oriented score. TM_pair averages the substrates
# across strands before transformation and has its own reference scale.
read_control <- function(panel) {
  x <- read.delim(file.path(tables,paste0("gu_positions_",panel,".tsv")))
  score_plasmid(x,ref,scores)
}
sample <- filter(read_control("final"),run=="SRR16892995")
print(sample %>% arrange(dyad,reverse) %>% select(dyad,reverse,context,kept,opportunities,TM,TM_pair) %>% head(8))
print(fit_plasmid(sample) %>% filter(model=="oxidation"))

# 3. Use an intercept in all fits. Weight by strand, by coverage
# or by paired dyad and keep separate fits for every library. Very
# sparse comparisons with fewer than 20 observations are unsupported.
for (panel in panels) {
  observed <- bind_rows(read_control(panel),reference)
  fits <- observed %>% group_by(across(all_of(keys))) %>%
    group_modify(~ fit_plasmid(.x)) %>% ungroup()
  print(fits %>% filter(weight=="within_dyads",model=="oxidation") %>%
    group_by(material) %>% summarise(libraries=n(),min_dyads=min(n),max_dyads=max(n),
                       low=min(value),mean=mean(value),high=max(value)))
  write_precise(observed,file.path(tables,paste0("gu_positive_",panel,".tsv.gz")))
  write_precise(fits,file.path(tables,paste0("gu_spike_slopes_",panel,".tsv")))
  cat(panel,nrow(observed),"strand positions and",nrow(fits),"coefficients saved in",tables,"\n")
}
