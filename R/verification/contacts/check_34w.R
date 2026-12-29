# Rscript verification/contacts/check_34w.R
# Check every cell, event-count threshold, raw library mean and
# adjusted interaction. Compare old and final GST ranks to the two
# distinct releases. Allow 1e-10 for the eight-library regressions and
# 1e-12 for direct averages and correlations, plus ten-digit rounding.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
history <- "34_regional/historical/eligible_gst"
earlier <- "../investigations/contacts/source"
cell <- c("k","u","p")
profile <- c(cell,"outcome")
gates <- c("spec","stage","mark")
checks <- list(
    correlation = check_axis_table("k36_correlations.tsv","measure",tolerance = 1e-12),
    averages = check_axis_table("k36_three.tsv",cell,tolerance = 1e-12),
    distribution = check_axis_table("k36_prevalence.tsv",profile,c("n_pos","n_gain_1","n_loss_1"),tolerance = 1e-12),
    interaction = check_axis_table("k36_grid_models.tsv",gates,tolerance = 1e-10,signs = c("difference","lo","hi")),
    readings = check_axis_table("k36_grid_samples.tsv",c(gates,"sample"),"batch",tolerance = 1e-10),
    estimates = check_axis_table("k36_three_library.tsv",profile,tolerance = 1e-10,signs = c("mean","lo","hi")),
    values = check_axis_table("k36_three_samples.tsv.gz",c(profile,"sample"),"batch",tolerance = 1e-10))
historical <- function(stem) fread(file.path(history,paste0(stem,".tsv")))
archived <- function(stem) fread(file.path(earlier,paste0(stem,"_eligible_rank.tsv")))
checks$old_grid <- check_columns(historical("k36_grid_models"),archived("k36_grid_models"),"earlier interactions",
                               gates,tolerance = 1e-10,relative = 5e-10,exact = "df")
checks$old_three <- check_columns(historical("k36_three_library"),archived("k36_three_library"),"earlier libraries",
                                profile,tolerance = 1e-10,relative = 5e-10,exact = "df")
# Independently reconstruct each quantile assignment with pandas on the
# retained profiles and compare all paired-correlation denominators.
d <- as.data.table(read_parquet(file.path(axis_retained,"context25.parquet")))
pd <- reticulate::import("pandas",convert = FALSE)
cut_group <- function(x) as.integer(array_from_file(pd$qcut(pd$Series(x),5L,labels = FALSE)$to_numpy())) + 1L
old <- d[, .(chrom,start,end,k = cut_group(adult_k36me2_meanrank),u = cut_group(adult_ub_response),
             p = cut_group(adult_change))]
checks$groups <- check_columns(fread(file.path(axis_tables,"k36_three_groups.tsv.gz")),old,"three fifths")
fields <- fread(file.path(axis_prior,"k36_correlations.tsv"))$measure
d[full_n < 10, full_total := NA_real_]
support <- crossprod(is.finite(as.matrix(d[, ..fields])))
checks$counts <- check_columns(fread(file.path(axis_tables,"k36_correlation_support.tsv")),
                                cbind(measure = fields,as.data.table(support)),"pair support")
# A library-model coefficient on balanced data must equal the direct
# difference calculated on the same group of genomic positions.
cells <- fread(file.path(axis_tables,"k36_three.tsv"))
models <- fread(file.path(axis_tables,"k36_three_library.tsv"))
computed <- models[p != "5_minus_1"]
computed[, p := as.integer(p)]
reference <- rbindlist(lapply(unique(computed$outcome),function(m)
              cells[, .(k,u,p,outcome = m,mean = get(paste0("adult_",m,"_response")))]))
checks$identity <- check_columns(computed,reference,"all 125 library identities",profile,tolerance = 1e-10)
# The earlier 'harmonized' step changed reading order alone. Confirm
# all four old GST estimates against both logs, the final ones separately.
for (stage in c("initial","harmonized","verified")) {
    path <- paste0("../investigations/contacts/logs/k36_context-",stage,".log")
    table <- grep("^ *(pooled|control) +(adult|P12) +gst ",readLines(path),value = TRUE)
    recorded <- fread(text = paste(trimws(table),collapse = "\n"),header = FALSE,
                  col.names = c("spec","stage","mark","difference","se","lo","hi","p","df"))
    measured <- if (stage == "verified") fread(file.path(axis_tables,"k36_grid_models.tsv")) else historical("k36_grid_models")
    checks[[stage]] <- check_columns(measured[mark == "gst"],recorded,paste(stage,"printed"),gates,
                                   tolerance = 5.0001e-5,exact = "df")
}
write_comparisons(checks,"34w.tsv")
# Quantify the change in sign, magnitude, nominal decisions and interval support.
for (source in c("k36_grid_models","k36_three_library")) {
    group <- if (source == "k36_grid_models") gates else profile
    value <- if (source == "k36_grid_models") "difference" else "mean"
    probability <- if (source == "k36_grid_models") "p" else "p_value"
    current <- fread(file.path(axis_tables,paste0(source,".tsv")))
    pair <- merge(historical(source),current,by = group,suffixes = c("_eligible","_clean"))
    a <- pair[[paste0(value,"_eligible")]]
    b <- pair[[paste0(value,"_clean")]]
    pair[, delta := b - a]
    pair[, sign_change := sign(a) != sign(b)]
    pair[, interval_change := sign(lo_eligible) != sign(lo_clean) | sign(hi_eligible) != sign(hi_clean)]
    pair[, nominal_change := (get(paste0(probability,"_eligible")) < .05) != (get(paste0(probability,"_clean")) < .05)]
    print(pair[, .(n = .N,different = sum(delta != 0),largest = max(abs(delta)),sign = sum(sign_change),
                   interval = sum(interval_change),nominal = sum(nominal_change))])
    write_precise(pair,paste0("verification/contacts/34w_",source,".tsv"))
}
