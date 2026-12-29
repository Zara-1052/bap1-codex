# 65_methylation_context/section_65m04_islands_tss.R
# Do annotation duplicates and unclassified reads explain the two reported coverage counts?
# Unit    One distinct autosomal CpG island or TSS interval in mm10.
# Inputs  65m01 annotations, eight adult Tabix exports, indexed FASTA.
# Outputs 65_methylation_context/tables/islands_tss_{total,classified}.rds,
#         island_tss_testability.tsv, island_tss_differences.tsv.gz.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m04_islands_tss.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/context_counts.R")
fasta <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
meta <- read_meta()
ids <- meta$sample_id[order(meta$release_order)]
target <- c("cgi","tss")
tested <- readRDS(file.path(tables,"tested.rds"))
annotated <- readRDS(file.path(tables,"annotated.rds"))
cutoff <- 10L

# 1. The verification kept the first occurrence of each coordinate.
# This removes 12 TSS annotation rows, including 10 tested rows.
regions <- bind_rows(lapply(target,function(ctx) {
  a <- annotated[[ctx]]
  d <- tested[[ctx]]
  a <- a[a$Chromosome %in% autosomes & !a$duplicate,]
  j <- match(arm_key(a),arm_key(d))
  stopifnot(all(a$tested==!is.na(j)))
  data.frame(context=context_label(ctx),chrom=a$Chromosome,start=a$Start,end=a$End,
             tested=a$tested,bed_num_contexts=d$num_contexts[j])
}))
regions$index <- seq_len(nrow(regions))
print(table(regions$context,regions$tested))

# 2. For each chromosome query the eight Tabix exports directly,
# independently of the 01c count matrices. Include one extra FASTA base
# to see a C at End-1 with its G at End. That site belongs to this BED.
observations <- function(chrom) {
  query <- regions[regions$chrom==chrom,]
  ranges <- GenomicRanges::GRanges(paste0("chr",chrom),IRanges::IRanges(query$start+1L,query$end+1L))
  bases <- Rsamtools::scanFa(fasta,param=ranges)
  query$ref_cpg <- Biostrings::vcountPattern("CG",bases,fixed=TRUE)
  sites <- tabix_sites(chrom,ids)
  reference <- site_bounds(sites$pos,query$start,query$end)
  query$observed_cpg <- reference$n
  counts <- sites$counts
  total <- counts[,,"num_total"]
  classified <- counts[,,"num_modC"]+counts[,,"num_C"]
  stopifnot(all(total>=classified))

  # 3. The first verification used num_total both at screening and in the
  # fitted fractions. Count only classified calls to restore the rule in
  # the context study. Retain both measurements on exactly the same rows.
  aggregate_calls <- function(depth) {
    mean_depth <- rowMeans(depth)
    use <- mean_depth>=cutoff
    hit <- site_bounds(sites$pos[use],query$start,query$end)
    medians <- vapply(seq_len(nrow(query)),function(i) {
      if (!reference$n[i]) return(0)
      median(mean_depth[(reference$left[i]+1L):reference$right[i]])
    },numeric(1))
    rows <- data.frame(query,pass_cpg=hit$n,median_mean_depth_all=medians)
    for (j in seq_along(ids)) {
      rows[[paste0("tot_",j-1L)]] <- site_sum(depth[use,j],hit)
      rows[[paste0("mc_",j-1L)]] <- site_sum(counts[use,j,"num_mC"],hit)
      rows[[paste0("hmc_",j-1L)]] <- site_sum(counts[use,j,"num_hmC"],hit)
    }
    rows
  }
  old <- aggregate_calls(total)
  fixed <- aggregate_calls(classified)
  cat(chrom,nrow(query),"intervals,",sum(old$pass_cpg!=fixed$pass_cpg),"different site counts\n")
  list(total=old,classified=fixed)
}
chunks <- lapply(autosomes,observations)
assemble <- function(rule) bind_rows(lapply(chunks,"[[",rule)) %>% arrange(index)
all_calls <- assemble("total")
classified <- assemble("classified")
stopifnot(identical(all_calls$index,classified$index),all(all_calls$pass_cpg>=classified$pass_cpg))
saveRDS(all_calls,file.path(tables,"islands_tss_total.rds"))
saveRDS(classified,file.path(tables,"islands_tss_classified.rds"))

# 4. A change in the identity of one depth column changes both the
# number of passing CpGs and the fractions on the remaining set.
testability <- function(rows,rule) {
  rows %>% group_by(context) %>% summarise(rule=rule,annotated_auto_unique=n(),untested=sum(!tested),
      untested_pct=100*mean(!tested),tested_but_no_passing_cpg=sum(tested & pass_cpg==0),
      untested_with_passing_cpg=sum(!tested & pass_cpg>0),
      site_count_match_pct=100*mean(pass_cpg[tested]==bed_num_contexts[tested]),
      ref_cpg_tested=sum(ref_cpg[tested]),used_cpg_tested=sum(pass_cpg[tested]),
      used_pct=100*used_cpg_tested/ref_cpg_tested,median_ref_cpg_tested=median(ref_cpg[tested]),
      median_used_cpg_tested=median(pass_cpg[tested]),median_depth_untested=median(median_mean_depth_all[!tested]),
      tested=sum(tested),.groups="drop")
}
support <- bind_rows(testability(all_calls,"total"),testability(classified,"classified"))
changes <- all_calls %>% select(context,chrom,start,end,tested,bed_num_contexts,original=pass_cpg) %>%
  mutate(classified=classified$pass_cpg,difference=classified-original)
print(support,width=Inf)
print(head(filter(changes,difference!=0)))
write_precise(support,file.path(tables,"island_tss_testability.tsv"))
write_precise(changes,file.path(tables,"island_tss_differences.tsv.gz"))
cat("Saved both denominators and every distinct coordinate in",tables,"\n")
