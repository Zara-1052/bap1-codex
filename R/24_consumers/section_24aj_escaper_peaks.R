# 24_consumers/section_24aj_escaper_peaks.R
# Does equalizing the global signal change the local histone-RNA association?
# Unit is an escaper peak for direction counts and one peak per named gene
# for RNA correlation. Inputs are the early-modality Section 96 cache, the
# original escaper calls and proxy tracks, and 24ac normalization factors.
# Outputs are tables/q4_section96.tsv, v4_q4_* and q4_peak_signals.tsv.gz.
# Working directory is research/R
# Rscript 24_consumers/section_24aj_escaper_peaks.R

library(data.table)
setDTthreads(1L)
source("24_consumers/interval_signals.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
study <- file.path(repos,"early-modality")
tables <- file.path(study,"plots/visualizations/tables")
tracks <- file.path(repos,"sdsc/bigwigs")
out <- "24_consumers/tables"
catalog <- reticulate::import("pandas",convert=FALSE)
peaks <- as.data.table(reticulate::py_to_r(catalog$read_csv(file.path(study,"escapers_FINAL.csv"))))
cache <- as.data.table(tsv_decimal(file.path(tables,"96_escaper_histone_signal.tsv")))
reported <- fread(file.path(tables,"96_escaper_histone_rna_correlations.tsv"))
offsets <- fread(file.path(out,"offsets_by_mark.tsv"))
factors <- fread(file.path(out,"v1_factors.tsv"))
marks <- c("H3K27ac","H3K27me3","H2AK119ub","ATAC","H3K4me3","H3K36me3","H3K27me1","MeCP2")
checked <- c("MeCP2","H2AK119ub","H3K36me3","H3K27ac","H3K27me3","ATAC")

# 24aj.1  Retain one eligible peak per gene for the RNA correlation ----
# Stable ties use the first peak in source order. Keep the unfiltered
# peaks when counting local chromatin gains and losses.
key <- c("peak_chrom","peak_start","peak_end","gene_symbol")
stopifnot(!anyDuplicated(cache,by=key),!anyDuplicated(peaks,by=key),nrow(peaks)==nrow(cache))
for (field in key[1:3]) stopifnot(all(peaks[[field]]==cache[[field]]))
columns <- c(key,"peak_dist_to_TSS","RNA_log2FC_KOvWT")
panel <- peaks[,..columns][cache,on=key]
panel[,source_row:=.I]
panel[,distance:=abs(peak_dist_to_TSS)]
eligible <- panel[!is.na(gene_symbol) & nzchar(gene_symbol) & is.finite(RNA_log2FC_KOvWT)]
nearest <- eligible[order(gene_symbol,distance,source_row,na.last=TRUE)][!duplicated(gene_symbol)]
panel[,used:=source_row %in% nearest$source_row]
print(panel[, .N,by=used])
write_precise(panel[,.(source_row,peak_chrom,peak_start,peak_end,gene_symbol,distance,RNA_log2FC_KOvWT,used)],
              file.path(out,"q4_membership.tsv"))
regions <- panel[,.(chrom=peak_chrom,start=peak_start-1L,end=peak_end)]
stopifnot(all(regions$end-regions$start==401L))
rna <- panel$RNA_log2FC_KOvWT

# 24aj.2  Move the mutant signal on the linear scale ----
# Original Section 96 used the difference of coverage means. The effect
# of a multiplicative offset thus varies with the local mutant signal.
main <- direct <- comparisons <- per_peak <- list()
for (assay in marks) {
  ctrl_file <- paste0(assay,if (assay=="ATAC") "ctrl.bw" else "Ctrl.bw")
  mut_file <- paste0(assay,if (assay=="ATAC") "mut.bw" else "Mut.bw")
  o <- offsets[mark==file.path("bigwigs",mut_file),offset_log2]
  signal_c <- panel[[paste0(assay,"_ctrl")]]
  signal_m <- panel[[paste0(assay,"_mut")]]
  stopifnot(length(o)==1L)
  rho_reported <- reported[delta_col==paste0(assay,"_delta"),rho]
  for (method in c("lab","depth")) {
    mutant <- if (method=="lab") signal_m else signal_m/2^o
    delta <- mutant-signal_c
    keep <- panel$used & is.finite(delta)
    correlation <- cor.test(rna[keep],delta[keep],method="spearman",exact=FALSE,continuity=FALSE)
    main[[paste(assay,method)]] <- data.table(mark=assay,scale=method,offset=o,n_genes=sum(keep),
        spearman_rho=unname(correlation$estimate),p=correlation$p.value,reported_rho=rho_reported,
        n_peaks=nrow(panel),peaks_delta_pos=sum(delta>0),peaks_delta_neg=sum(delta<0),
        mean_delta=mean(delta),median_log2_ratio=median(log2((mutant+.01)/(signal_c+.01))))
  }

  # 24aj.3  Re-extract every peak from the original BigWigs ----
  # Both routes divide by the full one-based closed width. The six-marker
  # verification used native sum rounding and five-decimal global factors.
  c_raw <- region_signals(file.path(tracks,ctrl_file),regions)
  m_raw <- region_signals(file.path(tracks,mut_file),regions)
  per_peak[[assay]] <- data.table(mark=assay,source_row=panel$source_row,used=panel$used,
      cached_ctrl=signal_c,cached_mut=signal_m,coverage_ctrl=c_raw$coverage_mean,
      coverage_mut=m_raw$coverage_mean,native_ctrl=c_raw$mean,native_mut=m_raw$mean,
      delta_lab=signal_m-signal_c,delta_depth=signal_m/2^o-signal_c)
  if (!(assay %in% checked)) next
  f <- native_factor(factors,paste0("bigwigs/",assay),"merged_pair")
  comparisons[[assay]] <- data.table(mark=assay,max_abs_diff_ctrl=max(abs(c_raw$mean-signal_c)),
                                     max_abs_diff_mut=max(abs(m_raw$mean-signal_m)))
  for (method in c("lab","factor_removed")) {
    d <- m_raw$mean/2^(if (method=="lab") 0 else f)-c_raw$mean
    direct[[paste(assay,method)]] <- data.table(mark=assay,scale=method,factor=f,n_peaks=length(d),
        n_pos=sum(d>0),n_neg=sum(d<0),mean_delta=mean(d),n_genes=sum(panel$used),
        spearman_rna=cor(rna[panel$used],d[panel$used],method="spearman"))
  }
}
print(rbindlist(main))
print(rbindlist(comparisons))
write_precise(rbindlist(main),file.path(out,"q4_section96.tsv"))
write_precise(rbindlist(direct),file.path(out,"v4_q4_section96.tsv"))
write_precise(rbindlist(comparisons),file.path(out,"v4_q4_agreement.tsv"))
write_precise(rbindlist(per_peak),file.path(out,"q4_peak_signals.tsv.gz"))
cat("Saved peak and one-per-gene changes in",out,"\n")

