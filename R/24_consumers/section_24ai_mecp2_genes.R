# 24_consumers/section_24ai_mecp2_genes.R
# How sensitive are gene-body changes at the laboratory MeCP2 gene set?
# Unit is a gene body used in the methylation project's Section 67d.
# Inputs are its 65 and 67 tables, the gene-body H2AK119ub table,
# the original proxy tracks and offsets from 24ac.
# Outputs are tables/q3_section67.tsv, q3_gene_changes.tsv.gz and
# q3_exact_rescaling.tsv, with separate approximate and exact factors.
# Working directory is research/R
# Rscript 24_consumers/section_24ai_mecp2_genes.R

library(data.table)
setDTthreads(1L)
source("24_consumers/interval_signals.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
downstream <- file.path(repos,"mariner_hi-c/biomodal/downstream")
tables <- file.path(downstream,"plots/visualizations/tables")
tracks <- file.path(repos,"sdsc/bigwigs")
out <- "24_consumers/tables"
k119ub <- fread(file.path(downstream,"data/k119ub_gene_signal.tsv"))
selected <- fread(file.path(tables,"65_mecp2_bound_no_methylation_genes.tsv"))
panel <- as.data.table(tsv_decimal(file.path(tables,"67_mecp2_no_meth_multimark.tsv")))
reported <- fread(file.path(tables,"67_per_mark_summary.tsv"))
offsets <- fread(file.path(out,"offsets_by_mark.tsv"))
file_id <- c(K27me3="H3K27me3Mut.bw",K27ac="H3K27acMut.bw",ATAC="ATACmut.bw")
pseudo <- 1e-4

# 24ai.1  Identify which published gene names have a finite body measurement ----
# A missing methylation call cannot establish absence of methylation.
# This historical selection uses the deposited Section 65 membership.
genes <- k119ub[symbol %in% selected$gene & is.finite(gb_log2fc)]
absent <- selected[!gene %in% genes$symbol]
write_precise(absent,file.path(out,"q3_missing_genes.tsv"))
cat(nrow(selected),"candidate rows,",nrow(genes),"matched bodies,",nrow(absent),"unmatched\n")
stopifnot(!anyDuplicated(genes$symbol),!anyDuplicated(panel$symbol),setequal(genes$symbol,panel$symbol))
panel <- panel[match(genes$symbol,symbol)]
stopifnot(all(abs(panel$K119ub-genes$gb_log2fc)<1e-12))
# Section 67 assigned these coordinates to GRanges without changing
# the start. Convert one-based closed to zero-based half-open intervals.
regions <- genes[,.(symbol,chrom=chr,start=start-1L,end)]
stopifnot(all(regions$end-regions$start==genes$width))

# 24ai.2  Reproduce the approximation and restore the pseudocount order ----
# The historical checker subtracted the offset from an existing log
# ratio. Recomputing after scaling mutant signal is different if either
# absolute level is near zero. The H2AK119ub ratio was already normalized
# to gene-body medians and is left untouched in both paths.
summaries <- details <- exact <- list()
for (assay in c(names(file_id),"K119ub")) {
  reported_row <- reported[mark==assay]
  original <- panel[[assay]]
  if (assay=="K119ub") {
    shift <- 0
    control <- mutant <- rep(NA_real_,nrow(genes))
    recovered <- recalculated <- genes$gb_log2fc
  } else {
    path <- file_id[[assay]]
    ctrl_file <- gsub("mut","ctrl",gsub("Mut","Ctrl",path,fixed=TRUE),fixed=TRUE)
    shift <- offsets[mark==file.path("bigwigs",path),offset_log2]
    stopifnot(length(shift)==1L)
    control <- region_signals(file.path(tracks,ctrl_file),regions)$coverage_mean
    mutant <- region_signals(file.path(tracks,path),regions)$coverage_mean
    recovered <- log2((mutant+pseudo)/(control+pseudo))
    recalculated <- log2((mutant/2^shift+pseudo)/(control+pseudo))
  }
  approximate <- original-shift
  details[[assay]] <- cbind(regions,data.table(mark=assay,control,mutant,original,recovered,
     approximate,recalculated,sign_changed=sign(recalculated)!=sign(approximate)))
  exact[[assay]] <- data.table(mark=assay,matched=nrow(genes),
          max_recovery_error=max(abs(recovered-original)),max_approximation_error=max(abs(recalculated-approximate)),
          n_changed=sum(sign(recalculated)!=sign(approximate)),n_positive=sum(recalculated>0),
          n_negative=sum(recalculated<0),median=median(recalculated),
          p=wilcox.test(recalculated,mu=0,exact=FALSE,correct=FALSE)$p.value,
          original_continuity_p=wilcox.test(original,mu=0,exact=FALSE,correct=TRUE)$p.value)

  # Keep the two-sided signed-rank convention of the audit separate
  # from the continuity-corrected P value in the laboratory table.
  for (method in c("lab","depth")) {
    values <- if (method=="lab") original else approximate
    y <- values[!is.na(values)]
    summaries[[paste(assay,method)]] <- data.table(mark=assay,scale=method,
         offset_removed=if (method=="lab") 0 else shift,n=length(y),median=median(y),
         n_pos=sum(y>0),n_neg=sum(y<0),wilcoxon_p=wilcox.test(y,mu=0,exact=FALSE,correct=FALSE)$p.value,
         reported_median=reported_row$median,reported_p=reported_row$p)
  }
}
print(rbindlist(summaries))
print(rbindlist(exact))
write_precise(rbindlist(summaries),file.path(out,"q3_section67.tsv"))
write_precise(rbindlist(exact),file.path(out,"q3_exact_rescaling.tsv"))
write_precise(rbindlist(details),file.path(out,"q3_gene_changes.tsv.gz"))
cat("Saved gene-body sensitivity and unmatched names in",out,"\n")

