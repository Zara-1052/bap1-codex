# 53_sequence/section_53j2_gene_ends.R
# Does including the last gene base change the P20 high/low contrasts?
# Unit: one P20 comparison with the original and GTF-restored end.
# Inputs: 53g memberships, 53h/i alternate moments, 53j and 53k fits.
# Outputs: 53_sequence/tables/gene_end_{estimates,summary,windows}.tsv.gz
# Working directory: research/R
# Rscript 53_sequence/section_53j2_gene_ends.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/sequence_effects.R")
tables <- "53_sequence/tables"
pools <- dna_pools()
data.table::setDTthreads(1L)
compare_groups <- c("P20_high","P20_low")
fields <- c(identity_terms,"model","feature","effect","outcome")

# 1. These analyses deliberately used the conservative exported end.
# Permit the final annotated base without changing the other-gene
# overlap test, the gene rank or the CpG support within each window.
changed <- list()
for (chr in autosomes) {
  regions <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))
  for (group in compare_groups) {
    key <- paste0(group,"00")
    a <- regions$masks[[key]]
    b <- regions$full_end[[key]]
    i <- which(a!=b)
    if (!length(i)) next
    changed[[paste(chr,group)]] <- data.frame(regions$windows[i,c("chrom","start","n")],group,
                          original=a[i],restored=b[i])
  }
}
windows <- bind_rows(changed)
print(windows)
write_precise(windows,file.path(tables,"gene_end_windows.tsv.gz"))

# 2. Refit all high/low comparisons. Retain the restricted model list
# in the sensitivity stage. Compare the two populations directly on
# the same omitted chromosomes before deriving interval limits.
revised <- list()
main <- list()
for (stage in c("full_end","full_end_match")) {
  data <- read_moment_panel(stage)
  for (key in names(data$sets)) {
    obj <- omit_chromosomes(data,data$sets[[key]])
    tag <- if (stage=="full_end_match") "match" else if (obj$prefix$version=="primary") "lab" else "sensitivity"
    stopifnot(obj$adequate)
    b <- coefficient_array(obj,short=tag=="sensitivity")
    if (tag=="lab") main[[obj$prefix$group]] <- b
    revised[[paste(tag,key)]] <- data.frame(stage=tag,report_lab(obj$prefix,b,pools)$effects)
  }
}
contrast <- main$P20_high-main$P20_low
info <- data.frame(source="lab",version="primary",spec="all",group="P20_high")
revised$contrast <- data.frame(stage="contrast",report_lab(info,contrast,pools)$effects)
new <- bind_rows(revised)
old <- lapply(c("lab","sensitivity","match","contrast"),function(stage) {
  file <- if (stage=="contrast") "lab_contrasts.tsv.gz" else paste0(stage,"_effects.tsv.gz")
  x <- data.table::fread(file.path(tables,file),data.table=FALSE)
  if (stage=="contrast") x <- filter(x,other=="P20_low")
  data.frame(stage,filter(x,group %in% compare_groups))
}) %>% bind_rows()
join <- c("stage",fields)
compare <- function(x) select(x,all_of(join),value,lo,hi,pool_lo,pool_hi)
results <- inner_join(compare(old),compare(new),by=join,suffix=c("_old","_new"),relationship="one-to-one") %>%
    mutate(change=value_new-value_old,sign_change=sign(value_new)!=sign(value_old),
           interval_change=(lo_new>0)!=(lo_old>0) | (hi_new<0)!=(hi_old<0),
           pool_change=(pool_lo_new>0)!=(pool_lo_old>0) | (pool_hi_new<0)!=(pool_hi_old<0))
stopifnot(nrow(results)==nrow(old),nrow(old)==nrow(new))
summary <- results %>% group_by(stage,outcome) %>% summarise(estimates=n(),max_abs=max(abs(change)),
               signs=sum(sign_change),intervals=sum(interval_change),pairs=sum(pool_change),.groups="drop")
print(summary)
write_precise(results,file.path(tables,"gene_end_estimates.tsv.gz"))
write_precise(summary,file.path(tables,"gene_end_summary.tsv.gz"))
cat("Saved both definitions for",nrow(results),"P20 estimates\n")
