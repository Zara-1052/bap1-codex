# Recreate every plot's numerical inputs and labels independently from
# the archived measurements. The original renderer supplies an additional
# comparison for all two-dimensional histogram centers and counts.
source("verification/contacts/architecture.R")
source("shared/formats.R")
figures <- "36_architecture/figures"
read_old <- function(name) fread(file.path(original36, name))
read_plot <- function(name) fread(file.path(tables36, name))
checks <- list()
checks$reference <- verify_architecture("matched_reference.tsv")
series <- read_plot("matched_reference.tsv")
stopifnot(max(abs(log2(series$day + 2) - series$log_day)) < 1e-14)
samples <- read_old("matched_samples.tsv")
assays <- c("pc","u10_near","hmc","mc","total")
original <- samples[match == "mid" & mode == "value" & assay %in% assays]
original[, `:=`(within = seq_len(.N)-1L, n = .N / 4), by = assay]
original[, group := floor(within/n)]
original[, center := floor(group / 2) + (group %% 2L - .5) * .14]
original[, x := center - .05 + (within %% n) * .1 / (n-1)]
points <- read_plot("matched_plot_points.tsv")
checks$points <- check_columns(points,original, "matched points", keys = c("assay","column"),
            fields = c("gain","loss","diff","group","center","x"), tolerance = 1e-12)
grouped <- original[, .(y = mean(diff),n = .N), by = .(assay,center)]
checks$means <- check_columns(read_plot("matched_plot_means.tsv"),grouped,"matched means",
            fields = names(grouped),tolerance = 1e-12)
effects <- read_old("matched_effects.tsv")[match == "mid" & mode == "value" & contrast == "interaction" & assay %in% assays]
checks$interval <- check_columns(read_plot("matched_plot_intervals.tsv"),effects,"matched intervals",
              fields = c("assay","estimate","lo","hi"), tolerance = 1e-13)
contexts <- read_plot("contexts_plot.tsv")
for (kind in c("original","corrected")) {
    raw <- if (kind == "original") read_old("within_regions.tsv") else read_plot("within_exact.tsv")
    selected <- contexts[version == kind]
    raw <- raw[contrast == "interaction" & mask %in% selected$mask & measure %in% selected$measure]
    checks[[kind]] <- check_columns(selected,raw,paste("contexts",kind),keys = c("mask","measure"),
          tolerance = 1e-12, relative = 5.1e-11)
}
audit <- read_old("boundary_audit.tsv.gz")
sorted <- data.table(x = sort(log10(audit[["chi-squared"]])), y = sort(log10(audit$recomputed)))
checks$sorted <- check_columns(read_plot("boundary_plot_sorted.tsv.gz"), sorted, "ordered statistics", tolerance = 1e-14)
plt <- reticulate::import("matplotlib.pyplot", convert = FALSE)
fig <- plt$figure()
ax <- fig$add_subplot(111L)
bin <- ax$hexbin(log10(audit[["chi-squared"]]),log10(audit$recomputed),gridsize = 46L,mincnt = 1L)
centers <- array_from_file(bin$get_offsets())
expected <- data.table(x = centers[,1], y = centers[,2], n = array_from_file(bin$get_array()))
plt$close(fig)
observed <- read_plot("boundary_plot_members.tsv.gz")[, .(n = .N), by = .(x = center_x,y = center_y)]
checks$hexagons <- check_columns(observed[order(x,y)],expected[order(x,y)],"log-scale hexagons",
                                tolerance = 1e-14, exact = "n")
correlations <- read_plot("boundary_plot_insulation.tsv")
for (name in c("Printed","Reassigned")) {
    data <- if (name == "Printed") read_old("boundary_effects.tsv") else read_old("recovered_effects.tsv")
    values <- data[scheme == "ice" & axis == "mature" & contrast == "controlAge"]
    compare <- values[seq(1L,nrow(values),by = 2L), .(kb = k * 25L, n, pearson)]
    checks[[name]] <- check_columns(correlations[assignment == name], compare, name, tolerance = 1e-12)
}
# Check the actual rendered PDFs and the numerical strings present in
# both the R rendering and the original source SVG.
labels <- list(matched = read_plot("matched_plot_intervals.tsv")$label,
               range = read_plot("range_plot_labels.tsv")$label,
               boundary_check = c("41,028", "Printed", "Reassigned", "100", "200", "400"),
               contexts = c("Exact PC1 thresholds","5hmCG","5mCG","Classified sum"),
               contexts_original = c("Historical comparison","5hmCG","5mCG","Classified sum"))
normalize <- function(x) gsub("[[:space:]]+", " ", paste(x, collapse = " "))
rendered <- list()
for (name in names(labels)) {
    path <- file.path(figures,paste0(name,".pdf"))
    text <- normalize(system2("pdftotext", c("-layout", path, "-"), stdout = TRUE))
    source <- if (name == "contexts_original") "contexts" else name
    svg <- normalize(readLines(file.path("../investigations/architecture/figures",paste0(source,".svg")),warn=FALSE))
    for (label in labels[[name]]) {
        required <- name %in% c("range","matched")
        rendered[[length(rendered)+1L]] <- data.table(name, label, in_pdf = grepl(normalize(label),text,fixed=TRUE),
                       in_source = if (required) grepl(normalize(label),svg,fixed=TRUE) else NA)
    }
}
render <- rbindlist(rendered)
write_precise(render, "verification/contacts/36n_render.tsv")
stopifnot(all(render$in_pdf), all(render$in_source,na.rm = TRUE))
write_comparisons(checks,"36n.tsv")
