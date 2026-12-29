# 63_chromatin_identity/section_63o2_thinned.R
# How often would a sparse mutant reference make ATAC_mut1 look exceptional?
# Unit    A locus and a binomial draw on mutant core fragments, with flank counts fixed.
# Inputs  63n random autosomal fragment counts and the historical NumPy binomial stream.
# Outputs 63_chromatin_identity/null/{thinned_totals.tsv,thinned_draws.tsv.gz}.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63o2_thinned.R

source("shared/precision.R")
source("shared/formats.R")
source("63_chromatin_identity/null_counts.R")
out <- "63_chromatin_identity/null"
d <- read.delim(file.path(out,"atac_null.tsv.gz"))
x <- null_matrix(d,"core")
y <- null_matrix(d,"flankB")
others <- paste0("ATAC_mut",2:6)
test_core <- x[,"ATAC_mut1"]
test_flank <- y[,"ATAC_mut1"]
ref_core <- rowSums(x[,others])
ref_flank <- rowSums(y[,others])
data.table::setDTthreads(1L)
probability <- .19
replicates <- 200L
seed <- 7L
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed)
draw_core <- function(n) as.numeric(array_from_file(rng$binomial(as.integer(n),probability)))

# 1. The stricter set matches both flank totals approximately.
# The second set only requires 20 reference core fragments before thinning.
criteria <- list(flank_matched=test_flank>=150 & test_flank<=300 & ref_flank>=300 & ref_flank<=560,
                 min_20=ref_core>=20)
print(vapply(criteria,sum,0))
summary <- samples <- list()
for (name in names(criteria)) {
  idx <- which(criteria[[name]])
  b <- test_flank[idx]
  d <- ref_flank[idx]
  # 2. Independently thin the two core counts in this order. Use all
  # draws for the odds ratio and the first 20 for the Fisher tail.
  observed <- lapply(seq_len(replicates),function(r) {
    a <- draw_core(test_core[idx])
    c <- draw_core(ref_core[idx])
    probability <- if (r<=20L) greater_probability(a,b,c,d) else NA_real_
    data.frame(set=name,rep=r-1L,locus=idx-1L,a=a,c=c,odds=smoothed_ratio(a,b,c,d),
               p_greater=probability,row.names=NULL)
  })
  table <- do.call(rbind,observed)
  samples[[name]] <- table
  # 3. Preserve the two additional draws used for the median diagnostic.
  # They advance the random stream before the next selection.
  x_med <- median(draw_core(test_core[idx]))
  ref_med <- median(draw_core(ref_core[idx]))
  summary[[name]] <- data.frame(set=name,loci=length(idx),n=nrow(table),odds_extreme=sum(table$odds>=3.08),
    odds_fraction=mean(table$odds>=3.08),n_p=sum(!is.na(table$p_greater)),
    p_extreme=sum(table$p_greater<=3.5e-4,na.rm=TRUE),p_fraction=mean(table$p_greater<=3.5e-4,na.rm=TRUE),
    median_test_core=x_med,median_ref_core=ref_med,median_test_flank=median(b),median_ref_flank=median(d))
}
summary <- do.call(rbind,summary)
print(summary)
write_precise(summary,file.path(out,"thinned_totals.tsv"))
write_precise(do.call(rbind,samples),file.path(out,"thinned_draws.tsv.gz"))
cat(sum(summary$n),"sampled tables and",sum(summary$n_p),"Fisher probabilities saved to",out,"\n")
