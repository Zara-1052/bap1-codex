# From research/R in mariner_env run   Rscript verification/rna/check_16j2.R
# The original trial used a real published table plus artificial libraries.
# Verify the failed correlation assertion separately from the FANS comparison.
suppressPackageStartupMessages(library(dplyr))
source("verification/rna/check_16e_embedded.R")
logs <- "../investigations/perturbation_rna/logs"
original <- "../investigations/perturbation_rna/results"
out <- "16_external_rna/tables"
audit <- "verification/rna"
trace <- readLines(file.path(logs,"implementation_checks.log"))
correlation <- result$summary$effect_pearson
# The logged numpy.isclose call used defaults, relative to 1.0.
reconstruction <- data.frame(n_genes = nrow(result$effects),subsets = nrow(result$candidates),
  mean_control_correlation = result$summary$mean_control_corr,effect_pearson = correlation,
  old_guard = abs(correlation-1) <= 1e-8+1e-5,new_guard = correlation > .95,
  maximum_log_cpm_error = max(abs(result$effects$reprocessed_log_cpm_effect-
         expected[match(result$effects$gene_id,g$gene_id)])),
  max_edgeR_difference = max(abs(result$effects$logFC-result$effects$reprocessed_log_cpm_effect)))
print(reconstruction)
stopifnot(any(grepl('assert np.isclose(summary["effect_pearson"],1.0)',trace,fixed = TRUE)),
          any(trace == "AssertionError"),!reconstruction$old_guard,reconstruction$new_guard)
readr::write_tsv(reconstruction,file.path(audit,"16e_earlier_guard.tsv"))

# Test all 144 feature-set decisions against the version saved before
# Slc8a1 was available. Compare each physical accession and panel separately.
decisions <- read.delim(file.path(out,"feature_set_controls.tsv"))
metadata <- read.delim(file.path(original,"sample_manifest.tsv"))
prior <- list(body = read.delim(file.path(original,"published_fingerprint_summary_body_pre_slc.tsv")),
              exon = read.delim(file.path(original,"published_fingerprint_summary_pre_slc.tsv")))
key <- c("panel","measure","selection","rep")
stopifnot(nrow(decisions) == 144L,!anyDuplicated(decisions[key]))
members <- function(panel,selection,measure) {
  d <- prior[[measure]]
  joined <- d$controls[d$panel == panel & d$selection == selection]
  stopifnot(length(joined) == 1L)
  strsplit(joined,";",fixed = TRUE)[[1L]]
}
for (i in seq_len(nrow(decisions))) {
  x <- decisions[i, ]
  stopifnot(x$rep == metadata$rep[match(x$run_accession,metadata$run_accession)],
    x$in_list == (x$run_accession %in% members(x$panel,x$selection,x$measure)),
    x$in_all_gene_body == (x$run_accession %in% members(x$panel,"all_genes","body")),
    x$affected == xor(x$in_list,x$in_all_gene_body))
}
body <- filter(decisions,measure == "body",affected)
writeLines(paste("Earlier stopping panel",unique(body$panel)))
failure <- paste0("RuntimeError: ",unique(body$panel)," control-set uncertainty across fingerprint feature sets")
stopifnot(length(failure) == 1L,identical(tail(readLines(file.path(logs,"contrast_membership_pre_slc.log")),1L),
                                         failure))

# These nine summaries extend the recorded sensitivity fits. Recompute
# their integer decisions from the archived edgeR outputs using key sets.
# Keep untested genes outside switch denominators. Allow 1e-12 on a
# correlation because of 15-digit decimal exports and summation order.
calls <- read.delim(file.path(out,"alternative_control_calls.tsv"))
read_prior <- function(name,mode) {
  folder <- c(exon = "public_de",body = "public_de_body",introns = "public_de_introns")[mode]
  d <- read.delim(file.path(original,folder,paste0(name,"_effects.tsv.gz")),row.names = 1L)
  stopifnot(!anyDuplicated(rownames(d)))
  d
}
checked <- lapply(seq_len(nrow(calls)),function(i) {
  x <- calls[i, ]
  a <- read_prior("top1_2b",x$measure)
  b <- read_prior(x$alternative,x$measure)
  common <- intersect(rownames(a),rownames(b))
  ids <- function(d,field) intersect(common,rownames(d)[d[[field]] < .01])
  changed <- function(d1,d2,field) length(setdiff(ids(d1,field),ids(d2,field)))
  earlier <- data.frame(main_only = nrow(a)-length(common),alternative_only = nrow(b)-length(common),
    both = length(common),changed_sign = sum(sign(a[common,"logFC"]) != sign(b[common,"logFC"])),
    lrt_lost = changed(a,b,"FDR"),lrt_gained = changed(b,a,"FDR"),
    ql_lost = changed(a,b,"QL_FDR"),ql_gained = changed(b,a,"QL_FDR"))
  deviations <- x[names(earlier)]-earlier
  r <- cor(a[common,"logFC"],b[common,"logFC"])
  data.frame(measure = x$measure,alternative = x$alternative,maximum_error = max(abs(deviations)),
             r_error = x$log2FC_r-r)
})
differences <- bind_rows(checked)
print(differences)
readr::write_tsv(differences,file.path(audit,"16j2.tsv"))
stopifnot(nrow(differences) == 9L,all(differences$maximum_error == 0),all(abs(differences$r_error) < 1e-12))
