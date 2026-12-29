# 65_gst_young/section_65gy10_library_quality.R
# Is the weak early GST signal explained by a failure to delete Bap1?
# Unit    A single pooled library. The core and flanks are counts of
#         fragment midpoints, or first reads in the independent check.
# Inputs  66n1 BAM summary, 65ga02 depths, 65ga04 core reads and
#         65ga08 inserts, gene core and flank counts.
# Outputs 65_gst_young/tables/ library_qc.tsv, bap1_retention.tsv,
#         first_read_retention.tsv and core_pools.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_young/section_65gy10_library_quality.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
lib <- read_gst("library_size.tsv")
qc <- read.delim("66_noncg/tables/GST_bam_qc.tsv")
core <- read_gst("bap1_midpoints.tsv")
first <- read_gst("bap1_first_reads.tsv")

# 1. Count assignments per MAPQ 15 autosomal pair. A fragment can
# overlap more than one peak. This ratio describes assignments per
# fragment. It does not enforce one vote per physical molecule.
i <- match(lib$track,qc$track)
stopifnot(!anyNA(i),!anyDuplicated(i),all(qc$path[i]==lib$bam))
lib$dup_rate <- 1-qc$unique_fragments[i]/(qc$proper_autosomal[i]/2)
for (set in c("adult","p13","p12","union")) {
  x <- gst_counts(set,"q15")
  stopifnot(identical(colnames(x),lib$track))
  lib[[paste0("frac_in_",set)]] <- colSums(x)/lib$frag_q15
}
print(lib[,c("track","dup_rate","frac_in_adult","frac_in_p13","frac_in_union")])
write_precise(lib,file.path(young_tables,"library_qc.tsv"))

# 2. Use the odds of a core hit given a core or flank hit. Divide
# each library's odds by pooled control odds after omitting that
# library. Clopper–Pearson bounds condition on a fixed reference.
retention <- function(k,m,k_ref,m_ref) {
  p_low <- if(k==0) 0 else qbeta(.025,k,m+1)
  p_high <- if(m==0) 1 else qbeta(.975,k+1,m)
  reference <- k_ref/m_ref
  c(retention=k/m/reference,ret_lo=(p_low/(1-p_low))/reference,
    ret_hi=(p_high/(1-p_high))/reference)
}
print(head(core))
young <- core$stage %in% c("P12","P13")
record <- list()
for (rule in c("all_gst_controls","same_stage_controls")) {
  for (i in seq_len(nrow(core))) {
    eligible <- core$genotype=="ctrl" & seq_len(nrow(core))!=i
    if (rule=="same_stage_controls") eligible <- eligible & young==young[i]
    k <- sum(core$core[eligible])
    f <- sum(core$flank[eligible])
    r <- retention(core$core[i],core$flank[i],k,f)
    record[[paste(rule,i)]] <- data.frame(reference=rule,core[i,],ref_core=k,ref_flank=f,
                           as.list(r),controls=paste(core$track[eligible],collapse=","))
  }
}
observations <- bind_rows(record)
print(observations %>% filter(reference=="same_stage_controls",genotype=="mut") %>%
      dplyr::select(track,core,flank,retention,ret_lo,ret_hi))
groups <- core %>% group_by(stage,genotype) %>% summarise(core=sum(core),flank=sum(flank),.groups="drop")
print(groups)
write_precise(observations,file.path(young_tables,"bap1_retention.tsv"))
write_precise(groups,file.path(young_tables,"core_pools.tsv"))

# 3. The separate first-read calculation pools all age-matched
# controls, including the focal library if it is a control. The
# command counted reads. The original normalization code is absent.
j <- match(first$bam,basename(lib$bam))
stopifnot(!anyNA(j),!anyDuplicated(j))
first$grp <- lib$age_token[j]
first$run <- lib$batch[j]
first$geno <- lib$genotype[j]
first$ratio <- first$core/first$flank
first$age <- ifelse(lib$stage[j]=="adult","adult","young")
first <- first %>% group_by(age) %>% mutate(
       pooled=sum(core[geno=="ctrl"])/sum(flank[geno=="ctrl"]),retention=ratio/pooled) %>% ungroup()
print(first %>% group_by(age,geno) %>% summarise(n=n(),lowest=min(retention),highest=max(retention),.groups="drop"))
write_precise(first,file.path(young_tables,"first_read_retention.tsv"))
cat("Saved pooled controls and both per-library retention calculations in",young_tables,"\n")
