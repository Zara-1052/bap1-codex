# From research/R run   Rscript verification/rna/check_14c.R
# Verify all model inputs against isolated reference traces from replay_14c.py.
# The first two columns in the design are intercept and selected status.
source("verification/rna/check_table.R")
source("14_perturbations/gene_comparisons.R")
out <- "14_perturbations/tables"
reference <- "../investigations/perturbation_rna/results"
traces <- "verification/rna/reference_14c"
variants <- c(historical = "", verified = "_verified", parent_id = "_parent_id", strict = "_strict")
sheets <- c("bap1_effects.tsv.gz", "published_gene_bap1_effects.tsv.gz", "candidate_selected_effects.tsv",
            paste0("selected_direction_metrics", variants, ".tsv"),
            paste0("selected_correlations", variants, ".tsv"))
checks <- do.call(rbind, lapply(sheets, function(file) {
  cat("Checking", file, "\n")
  # Panel sorting differs for the locus-verified and original lists.
  key <- if (startsWith(file,"selected_direction")) {
    c("stage","panel","direction","threshold","long_genes","population")
  } else if (startsWith(file,"selected_correlation")) {
    c("stage","panel","threshold","group")
  } else NULL
  x <- read_check(file.path(out, file))
  y <- read_check(file.path(reference, file))
  if ("long_genes" %in% names(y)) y$long_genes <- toupper(y$long_genes)
  compare_sheet(x, y, file, key = key, exact = c("start","end","length","block"),
                signed = c("bap1","published_effect","conditional_difference"),
                atol = if (length(key)) 1e-9 else 1e-12, rtol = if (length(key)) 1e-9 else 1e-12)
}))
write.table(checks, "verification/rna/14c.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# Recalculate every matrix from the independent gene tables and compare its
# exact row order, binary entries, decile labels and cluster assignments.
reference_fits <- read.delim(file.path(traces, "coefficients.tsv"), quote = "")
effects <- read.delim(file.path(out,"bap1_effects.tsv.gz"), quote = "", na.strings = c("", "NA"))
matrix_checks <- list()
for (variant in names(variants)) {
  sets <- read.delim(file.path(out, paste0("published_gene_sets", variants[[variant]], ".tsv")),
                    quote = "", na.strings = c("", "NA"))
  for (panel in unique(sets$panel)) {
    membership <- sets[sets$panel == panel, ]
    for (stage in c("adult","p12")) for (threshold in c(10,50)) {
      use <- effects$stage == stage & effects$chrom %in% paste0("chr",1:19) &
             is.finite(effects$bap1) & !is.na(effects$baseline) & effects$baseline >= threshold
      eligible <- effects[use, ]
      eligible$direction <- membership$direction[match(eligible$gid, membership$gid)]
      for (direction in c("loss","gain")) for (long_only in c(FALSE, TRUE)) {
        tag <- paste(variant, panel, stage, threshold, direction, as.integer(long_only), sep = "_")
        current <- compare_direction(eligible, direction, long_only)
        fit <- reference_fits[reference_fits$tag == tag, ]
        if (is.null(current)) { stopifnot(!nrow(fit)); next }
        stopifnot(nrow(fit) == 1L)
        expected <- read.delim(file.path(traces, paste0(tag,".tsv.gz")), quote = "")
        observed <- current$genes
        if (!identical(observed$gid, expected$gid)) stop("Different membership or order ", tag)
        X <- current$design
        encoded <- do.call(paste0, c(list("x"), as.list(as.data.frame(X))))
        wrong <- which(encoded != expected$design)
        bin_issues <- observed$length_bin != expected$length_bin |
                      observed$expression_bin != expected$expression_bin
        d <- current$fit$terms["selected", ]
        changes <- abs(c(d$estimate - fit$coefficient, d$se - fit$standard_error,
                         d$low - fit$low, d$high - fit$high))
        max_delta <- function(a,b) {
          if (!identical(is.na(a), is.na(b))) return(Inf)
          max(abs(a-b), na.rm = TRUE)
        }
        matrix_checks[[tag]] <- data.frame(
          tag, genes = nrow(observed), genes_unchanged = identical(observed$gid, expected$gid),
          columns = ncol(X), rank = current$fit$rank, blocks = current$fit$blocks,
          same_dimensions = ncol(X) == fit$cols & nrow(X) == fit$n &
            current$fit$rank == fit$rank & current$fit$blocks == fit$clusters,
          block_errors = sum(observed$block != expected$block),
          length_errors = sum(observed$length != expected$length),
          tied_lengths = sum(duplicated(observed$length)),
          tied_at_cut = sum(log10(observed$length) %in% current$length_breaks[-c(1,length(current$length_breaks))]),
          bin_errors = sum(bin_issues), design_errors = length(wrong),
          first_diff = if (length(wrong)) observed$gid[wrong[1]] else "",
          d_baseline = max_delta(observed$baseline, expected$baseline),
          d_signed = max_delta(observed$signed_effect, expected$signed_effect),
          d_bap1 = max_delta(observed$bap1, expected$bap1), d_q = max_delta(observed$q, expected$q),
          d_coef = changes[1], d_se = changes[2], d_low = changes[3], d_high = changes[4])
      }
    }
  }
  cat(variant, "cumulative fits", length(matrix_checks), "\n")
}
tab <- do.call(rbind, matrix_checks)
stopifnot(setequal(tab$tag, reference_fits$tag), !anyDuplicated(tab$tag))
tab$pass <- with(tab, genes_unchanged & same_dimensions & block_errors == 0 &
                   length_errors == 0 & bin_errors == 0 & design_errors == 0 &
                   d_baseline < 1e-9 & d_signed < 1e-12 & d_bap1 < 1e-12 & d_q < 1e-12 &
                   d_coef < 1e-9 & d_se < 1e-9 & d_low < 1e-9 & d_high < 1e-9)
write.table(tab, "verification/rna/14c_designs.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(head(tab[!tab$pass, ], 8))
cat(sum(tab$genes), "gene entries across", nrow(tab), "fits\n")
print(sapply(tab[grep("^d_",names(tab))], max))
# Additional deterministic stress check for duplicate quantile boundaries.
# At 0 and 1 two internal cut points coincide with each extreme. The first
# occupied interval includes its lower boundary and the rest are right closed.
tie_case <- c(rep(0, 5), 1, 2, 3, rep(4, 3))
bands <- quantile_band(tie_case)
stopifnot(identical(as.integer(bands), c(rep(1L, 6), 2L, 3L, rep(4L, 3))))
write_checks(checks, "verification/rna/14c.tsv")
stopifnot(all(tab$pass))
