# 59_masking/section_59c_restricted_estimates.R
# Do the original DNA effects persist at CpGs visible to chromatin alignment?
# Unit: a paired summit, then one mean per lab pool in a selected set.
# Inputs: 59a–b sequence and DNA summaries, 01a pool labels and 46 pool contrasts.
# Outputs: 59_masking/tables/{coverage.tsv,cg_effects.tsv.gz,selected_loci.rds,
# panels.rds,dropouts.tsv,alignment_effects.tsv}
# Working directory: research/R
# Rscript 59_masking/section_59c_restricted_estimates.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/visible_panels.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
loci <- masked_loci()
pools <- dna_pools()
groups <- visibility_groups(loci)
regions <- c("core","flank","spatial")
focus <- c("atac_loss","atac_gain","ub_gain","ring_gain","ub_Uup_Rgain")

# 1. An N at the summit and an N in the entire 4,001 bp span
# answer different questions. Count visible bases and measured
# sites before using a requirement that both windows contribute.
coverage <- bind_rows(lapply(names(groups),function(name)
              data.frame(panel=name,mask_coverage(loci[groups[[name]], ]))))
print(filter(coverage,panel %in% focus) %>% select(panel,n_all,summit_visible,full4k_clear,
                                     unmasked401,unmasked_flank))
write_precise(coverage,file.path(mask_tables,"coverage.tsv"))
saveRDS(groups,file.path(mask_tables,"panels.rds"))

# 2. Track individual rows across grid and summit filters. A fully
# clear span is a selection test with original DNA values. A visible
# CpG grid changes both the population and which bases are counted.
eligible <- supported_loci(loci)
print(loci[head(which(groups$atac_loss & eligible$all & !eligible$flanks75)),
       c("source","row","chrom","center","core_all","core_flanks75","flank_all","flank_flanks75")])
members <- list()
for (panel in names(groups)) for (rule in names(eligible)) {
  rows <- which(groups[[panel]] & eligible[[rule]])
  members[[paste(panel,rule)]] <- rows
}
saveRDS(members,file.path(mask_tables,"selected_loci.rds"))
dropouts <- expand.grid(panel=names(groups),selection=names(eligible),stringsAsFactors=FALSE)
dropouts$n <- lengths(members[paste(dropouts$panel,dropouts$selection)])
dropouts$lost <- vapply(dropouts$panel,function(name) sum(groups[[name]] & eligible$all),0.0)-dropouts$n
write_precise(dropouts,file.path(mask_tables,"dropouts.tsv"))

# 3. Use one response for each pool after averaging over summits.
# Pair center and flanks before averaging. Estimate genomic variation
# in adult change from the 19 leave-one-autosome-out means. The
# sex- and batch-adjusted pool model answers a separate question.
window_summary <- function(values,chr) {
  stopifnot(all(is.finite(values)))
  means <- pool_matrix(colMeans(values),pools)
  changes <- vapply(dna_marks,function(mark) {
    x <- values[,paste0(pools$sample_id,"_",mark),drop=FALSE]
    rowMeans(x[,13:16,drop=FALSE])-rowMeans(x[,9:12,drop=FALSE])
  },numeric(nrow(values)))
  dim(changes) <- c(nrow(values),3L)
  colnames(changes) <- dna_marks
  omitted <- omit_chromosome(chr,changes)
  interval <- genomic_interval(omitted)
  data.frame(mark=dna_marks,chr_lo=interval$lo,chr_hi=interval$hi,
          age_comparisons(t(means),pools),means,row.names=NULL,check.names=FALSE)
}
out <- list()
for (grid in visibility_sets) {
  profiles <- masked_signals(loci,grid,pools)
  compare <- if (grid=="all") names(eligible) else grid
  for (panel in names(groups)) for (rule in compare) {
    i <- members[[paste(panel,rule)]]
    if (!length(i)) next
    chr <- loci$chrom[i]
    core <- matrix(profiles[i,"core", ],nrow=length(i),dimnames=list(NULL,lab_fields(pools)))
    flank <- matrix(profiles[i,"flank", ],nrow=length(i),dimnames=list(NULL,lab_fields(pools)))
    signals <- list(core=core,flank=flank,spatial=core-flank)
    for (region in regions) {
      key <- paste(panel,rule,grid,region)
      out[[key]] <- data.frame(panel,n_all=sum(groups[[panel]]),selection=rule,grid,
            n=length(i),n_chr=n_distinct(chr),region,window_summary(signals[[region]],chr),check.names=FALSE)
    }
  }
  cat(grid,length(out),"panel, selection and window combinations\n")
  rm(profiles)
  invisible(gc())
}
estimates <- bind_rows(out)
display <- estimates %>% filter(panel %in% focus,selection==grid,grid!="masked",
     (startsWith(panel,"atac") & region=="spatial" & mark=="hmc") |
     (!startsWith(panel,"atac") & region=="core" & mark=="total")) %>%
     select(panel,grid,n,region,mark,adult,adult_lo,adult_hi,chr_lo,chr_hi)
print(display)
write_precise(display,file.path(mask_tables,"alignment_effects.tsv"))
write_precise(estimates,file.path(mask_tables,"cg_effects.tsv.gz"))
cat(nrow(estimates),"effects saved under",mask_tables,"\n")
