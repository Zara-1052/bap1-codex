# Rscript verification/contacts/check_37j.R
# Recompute coordinates of each point and interval from the original
# reference tables, including the decimal boundary of panel A.
source("verification/contacts/compare.R")
old <- "../investigations/nuclear/results"
out <- "37_nuclear/tables"
studies <- strsplit(Sys.getenv("HIC_NUCLEAR_STUDIES", "lab100,lab25"), ",", fixed = TRUE)[[1]]
checks <- list()
e <- fread(file.path(old, "enh_loci.tsv.gz"))
values <- fread(file.path(old, "public_by_locus.tsv.gz"))
scores <- dcast(values[startsWith(sample, "d14")], locus + group ~ sample, value.var = "balanced_oe_enh")
scores[, measured := log2(d14_etv1KD_NovaXP_setA / d14_ctrl_NovaXP_setA)]
notes <- e[scores, on = c("locus", "group")]
checks$day14 <- check_columns(fread(file.path(out, "figure_etv1.tsv")), notes, "Etv1 day 14", "locus",
          fields = c("group", "d14_log2KD", "measured"), tolerance = 1e-12)
keys <- c("enh_to_enh", "lab_to_lab", "gene_to_gene", "strong_vs_NC_to_enh", "etv1_tx_loss_to_enh",
          "etv1_tx_gain_to_enh", "brd4_tx_loss_to_enh")
for (study in studies) {
    sample <- fread(file.path(old, paste0(study, "_contrasts.tsv.gz")))[
        scale == "balanced" & omit == "none" & metric == "preference" & contrast == "enh_to_enh"]
    sample[, fold := 2^log2]
    sample[, at := 3 * as.integer(startsWith(sample, "adult")) + as.integer(grepl("_mut_", sample))]
    sample[, c("x", "mean_fold") := .(at + c(-.21, 0, .21), mean(fold)), by = at]
    checks[[paste(study, "B")]] <- check_columns(fread(file.path(out, paste0("figure_", study, "_samples.tsv"))),
                                         sample, paste(study, "samples"), "sample", tolerance = 1e-12)
    effects <- fread(file.path(old, paste0(study, "_effects.tsv.gz")))[
        scale == "balanced" & metric == "preference" & test %in% c("early", "adult") & contrast %in% keys]
    effects[, y := c(7.6,6.6,5.6,4.2,2.55,1.55,.55)[match(contrast,keys)] + .15*(1-2*(test=="adult"))]
    checks[[paste(study, "C")]] <- check_columns(fread(file.path(out, paste0("figure_", study, "_estimates.tsv"))),
                     effects, paste(study, "effects"), c("contrast", "test"),
                     fields = c("percent", "percent_lo", "percent_hi", "y"), tolerance = 2e-9)
}
write_comparisons(checks, paste0("37j_", studies[1], ".tsv"))
