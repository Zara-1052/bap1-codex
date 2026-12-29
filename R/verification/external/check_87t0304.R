# Rscript verification/external/check_87t0304.R
# A direct key-based comparison against 20d, followed by the two
# historical audits. Counts and sample identities must agree exactly.
# Spearman and log2 ratios use 2e-13 for independent double reductions.
source("verification/core/compare.R")
source("87_activity_history/history_counts.R")
root <- "../reviews/opus_audit/astra_timing"
auditor <- file.path(root,"results/counts")
reviewer <- file.path(root,"verify/results")
other <- "20_fragments/tables/site_counts"
samples <- read_tsv(file.path(history_tables,"ac_samples.tsv"))
proper <- load_history("proper")
matrix <- load_history("matrix")
sites <- load_history("audit_sites")
windows <- load_history("frank_windows")
tests <- list()
tests$samples <- compare_tables(samples,file.path(auditor,"libraries.tsv"),"auditor labels")
tests$verified <- compare_tables(samples[c("sample","stage","gt","collection","total_unique")],
                                 file.path(reviewer,"libraries.tsv"),"reviewer labels")
tests$half <- compare_tables(file.path(history_tables,"half_ratios.tsv"),
  file.path(auditor,"check_p12_second_extraction.tsv"),"one orientation",
  numeric_fields=c("late_early_log2_full","late_early_log2_half","frac_counted_half","site_spearman"),atol=2e-13)

base <- as.data.frame(readRDS(file.path(other,"panels.rds"))$sites)
ix <- match(paste(sites$panel,sites$source_index),paste(base$source,base$i))
stopifnot(!anyNA(ix),!anyDuplicated(ix),all(sites$chrom==base$chrom[ix]),all(sites$center==base$center[ix]))
all_sites <- matrix$panel=="frank"
pos <- matrix$source_index[all_sites]+1L
stopifnot(all(pos==which(with(windows$positions,clean & distal))))
four <- lapply(samples$sample,function(s) {
  x <- readRDS(file.path(other,paste0(s,".rds")))
  stopifnot(all(matrix[all_sites,s]==windows$core[pos,s]),
            all(matrix[all_sites,paste0(s,"_outer")]==windows$far[pos,s]),
            all(x[base$source=="frank","unique_2000"]==windows$core[,s]+windows$near[,s]))
  counts <- list(all=proper[sites$full_row,s],unique=matrix[sites$full_row,s])
  do.call(rbind,lapply(names(counts),function(k) {
    old <- x[ix,if(k=="all") "proper_500" else "unique_500"]
    new <- counts[[k]]
    if (any(old!=new)) {print(sites[which(old!=new)[1],]);stop(s," ",k)}
    data.frame(sample=s,filter=k,n_sites=length(new),n_identical=sum(old==new),
          max_abs_diff=max(abs(old-new)),sum_mine=sum(new),sum_astra=sum(old))
  }))
})
tests$cross <- compare_tables(do.call(rbind,four),file.path(auditor,"check_vs_astra_counts.tsv"),"two filters")
# The reviewer used a union by genomic coordinate, not by weight record.
weights <- readRDS("37_nuclear/tables/history_weights.rds")
h <- unique(subset(weights,model=="all_measured" & (w_high>0 | w_low>0),select=c(chrom,center)))
rows <- which(sites$panel=="lineage")
frank <- which(sites$panel=="frank")
key <- function(x) paste(x$chrom,x$center)
stopifnot(!anyDuplicated(key(sites[rows,])))
weighted <- rows[match(key(h),key(sites[rows,]))]
id <- c(frank,weighted)
verified <- sites[id,c("panel","chrom","center","label")]
verified$label[verified$panel=="lineage"] <- "weighted"
verified$panel[verified$panel=="lineage"] <- "history"
for (s in samples$sample) {
  verified[[paste0(s,"|core")]] <- matrix[sites$full_row[id],s]
  verified[[paste0(s,"|far")]] <- matrix[sites$full_row[id],paste0(s,"_outer")]
}
v <- read_parquet(file.path(reviewer,"counts.parquet"))
tests$union <- compare_tables(verified,v,"nonzero weights and strict peaks",keys=c("panel","chrom","center"))
# Reproduce the anonymous coordinate lookup in vestimate. Report each
# of the 527,238 comparisons even though the panel keys are shared.
identity <- do.call(rbind,lapply(c("frank","history"),function(k) {
  z <- v[v$panel==k,]
  keys <- if (k=="frank") frank else rows
  i <- match(key(z),key(sites[keys,]))
  eq <- as.matrix(z[paste0(samples$sample,"|core")])==as.matrix(matrix[sites$full_row[keys[i]],samples$sample])
  data.frame(panel=k,sites=nrow(z),missing_in_auditor=sum(is.na(i)),equal_values=sum(eq),total_values=length(eq))
}))
tests$identity <- compare_tables(identity,file.path(reviewer,"count_identity.tsv"),"verifier join")
cat(nrow(windows$core)*ncol(windows$core),"complete Frank centers checked against 20d,",
    sum(all_sites)*length(samples$sample),"far flanks against 87t02\n")
save_comparison(do.call(rbind,tests),"verification/external/87t0304.tsv")
