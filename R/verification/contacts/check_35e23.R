# Rscript verification/contacts/check_35e23.R
# Require exact memberships, observed sign counts and 1e-10 addition
# error plus the decimal output term. Independently compare the first
# implementation's win fraction and error reduction on the same triples.
source("verification/contacts/axis_comparison.R")
out <- "35_partners/tables"
keys <- c("subset","adjustment","outcome")
checks <- list(
    chrom = check_axis_table("partner_covariance_chrom.tsv.gz", c("chrom",keys),
                   c("triples","anchors"),tolerance = 1e-10,folder = out),
    combined = check_axis_table("partner_covariance.tsv",keys,
                   c("chromosomes","triples","anchors","chrom_positive"),tolerance = 1e-10,folder = out,
                   signs = c("scaled_gain","gain_low","gain_high","mae_saved")))
table <- fread(file.path(out,"partner_covariance.tsv"))
prior <- fread(file.path(out,"choice_P13_ice_ctrl.tsv"))
measure <- table[adjustment %in% c("unadjusted","sex_interaction") & outcome %in% c("fraction","total"),
    .(subset,outcome = ifelse(adjustment == "sex_interaction",paste0("null",outcome),outcome),
      triples,anchors,win_fraction = win,mae_saved)]
selected <- prior[measure,on = .(subset,outcome),nomatch = NULL]
checks$independent <- check_columns(measure,selected,"35d3 direct link",c("subset","outcome"),fields = names(measure),
                                        exact = c("triples","anchors"),tolerance = 1e-9)
write_comparisons(checks,"35e23.tsv")
