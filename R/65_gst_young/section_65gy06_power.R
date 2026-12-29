# 65_gst_young/section_65gy06_power.R
# Would the fewer young replicates alone erase the GST signal in adult libraries?
# Unit    A balanced subset of adult control and mutant libraries.
# Inputs  65ga02 full depths and 65ga08 q15 counts in fixed August regions.
# Outputs 65_gst_young/tables/ power_subsets.tsv, power_adult.tsv,
#         power_summary.tsv and power_fits/*.rds with region-level results.
# From research/R in R_env run
# Rscript 65_gst_young/section_65gy06_power.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/count_models.R")
seed <- 20261219L
draws <- 20L
folder <- file.path(young_tables,"power_fits")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
lib <- read_gst("library_size.tsv")
adult <- lib[cohorts(lib)$adult14,]
x <- gst_counts("adult","q15")
rownames(x) <- gst_region("adult")$rid

# 1. Enumerate distinct subsets, crossing the control and mutant
# choices. Among seven replicates there are 441 ways to choose
# five of each or two of each. Among five there are 100 two-of-each
# choices. Keep the draw order and the contributing sample names.
select_groups <- function(d,k,n=NULL) {
  control <- combn(d$track[d$genotype=="ctrl"],k,simplify=FALSE)
  mutant <- combn(d$track[d$genotype=="mut"],k,simplify=FALSE)
  combinations <- expand.grid(ctrl=seq_along(control),mut=seq_along(mutant))
  if(!is.null(n) && n<nrow(combinations)) combinations <- combinations[sample(nrow(combinations),n),]
  lapply(seq_len(nrow(combinations)),function(i) {
    c(control[[combinations$ctrl[i]]],mutant[[combinations$mut[i]]])
  })
}
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(seed)
five <- select_groups(adult,5L,draws)
two_september <- select_groups(adult[adult$batch==250917,],2L)
two <- select_groups(adult,2L,draws)
names(five) <- paste0("s5v5_7v7_",seq_along(five))
names(two_september) <- paste0("s2v2_250917_",seq_along(two_september))
names(two) <- paste0("s2v2_7v7_",seq_along(two))
groups <- c(five,two_september,two)
assignments <- data.frame(subset=names(groups),design=sub("_[0-9]+$","",names(groups)),
                          libs=vapply(groups,paste,"",collapse=","),row.names=NULL)
print(table(assignments$design))
print(head(assignments,2))
write_precise(assignments,file.path(young_tables,"power_subsets.tsv"))

# 2. The first fit shows exactly which samples and rows determine
# the reported number of changes. Recompute exposures within each
# subset and refit the original genotype-only analysis.
test_adult <- function(id) {
  tracks <- groups[[id]]
  d <- adult[match(tracks,adult$track),]
  stopifnot(!anyNA(d$track),sum(d$genotype=="ctrl")==sum(d$genotype=="mut"))
  result <- lab_wald(x[,tracks],d$diffbind_libsize,d$genotype)
  saveRDS(result,file.path(folder,paste0(id,".rds")))
  fit <- result$table
  called <- fit$padj<threshold
  cat(id,sum(called),"calls,",sum(!result$keep),"all-zero regions excluded\n")
  data.frame(set="adult",assignments[assignments$subset==id,],n_regions=nrow(fit),n_calls=sum(called),
      up=sum(called & fit$lfc>0),down=sum(called & fit$lfc<0),min_fdr=min(fit$padj))
}
first <- test_adult(names(five)[1])
print(first)
# The jobs are deterministic once the groups have been drawn.
later <- parallel::mclapply(names(groups)[-1],test_adult,mc.cores=workers,mc.set.seed=FALSE)
if (any(vapply(later,inherits,TRUE,"try-error"))) stop("A subset fit did not finish")
results <- do.call(rbind,c(list(first),later))
stopifnot(identical(results$libs,assignments$libs))
write_precise(results,file.path(young_tables,"power_adult.tsv"))

# 3. The distribution over overlapping subsets is descriptive.
# These subsamples reuse the same adults, with correlated calls.
ranges <- lapply(split(results$n_calls,results$design),function(y) {
  data.frame(n=length(y),median=median(y),q10=unname(quantile(y,.1)),
             q90=unname(quantile(y,.9)),min=min(y),max=max(y),frac_zero=mean(y==0))
})
summary <- data.frame(design=names(ranges),do.call(rbind,ranges),row.names=NULL)
print(summary)
write_precise(summary,file.path(young_tables,"power_summary.tsv"))
cat("Saved",nrow(results),"balanced adult comparisons in",young_tables,"\n")
