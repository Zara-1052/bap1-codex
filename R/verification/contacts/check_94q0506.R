# Rscript verification/contacts/check_94q0506.R
# Verify code identities before summarizing. Every bin, accession, split,
# exclusion and decile must match, including ties. Use 1e-12 for within-date
# and across-date means of log2 ratios. The first panel B file has 4 decimals.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
source("shared/formats.R")
prior <- "../reviews/opus_audit/factcheck"
second <- file.path(prior, "verify")
distance <- function(name) fread(file.path("94_claims/tables/distance", name), stringsAsFactors = FALSE)
activity <- function(name) fread(file.path("94_claims/tables/activity", name), stringsAsFactors = FALSE)
checks <- list()
source_counts <- "../investigations/ub_composition/sensitivity/results/counts"
old <- fread(file.path(source_counts, "territory.tsv"))[scheme == "main", .(code, count = bins)]
checks$bins <- check_columns(distance("bin_codes.tsv.gz")[start_rule == "as_read"], old, "eligible bin counts", "code")
metadata <- fread("../investigations/fragments/results/public_metadata.tsv")
frags <- distance("fragment_codes.tsv.gz")[start_rule == "as_read"]
runs <- metadata[grepl("^H2AK119ubLate(Ctrl|Mut)[0-9]$", public_name), run_accession]
checks$fragments <- check_columns(frags, rbindlist(lapply(runs, function(id)
  fread(file.path(source_counts, paste0("lab_", id, ".tsv.gz")))[variant == "q30_dedup" & scheme == "main",
                                   .(srr = id, code, count)])), "unique lab fragments", c("srr", "code"))
stopifnot(all(with(frags, code == lab + 8 * (overlay + 4 * (band + 12 * (nuclear_tier + 6 * total_tier))))))
observed <- distance("composition.tsv")[start_rule == "as_read"]
ref <- fread(file.path(prior, "panelB_composition.tsv"))
keys <- c("measure", "gene_set", "distance")
checks$composition <- check_columns(observed, ref, "panel B fractions", keys, tolerance = 5e-5)
rounded <- copy(observed)
for (col in setdiff(names(ref), keys)) set(rounded, j = col, value = round(rounded[[col]], 4))
checks$display <- check_columns(rounded, ref, "panel B printed", keys)
combined <- dcast(observed, gene_set + distance ~ measure, value.var = "frac_not_quiet")
setnames(combined, c("gene_set", "distance", "territory_bins", "control_fragments_6libs"),
                   c("gs", "dist", "terr_frac_not_quiet", "frac_not_quiet"))
checks$full <- check_columns(combined, fread(file.path(second, "v_fc2_panelB_composition.tsv")),
                             "fractions full precision", c("gs", "dist"), tolerance = 1e-12)
curves <- distance("distance_effects.tsv")[start_rule == "as_read"]
setnames(curves, "distance", "dist")
checks$curves <- check_columns(curves, fread(file.path(second, "v_fc2_panelB_effects.tsv")),
                              "panel B date means", c("set", "dist"), tolerance = 1e-12)
for (label in c("as_read", "workbook")) {
  path <- if (label == "as_read") "../investigations/ub_composition/sensitivity/results" else
                                   "92_provenance/tables/overlay/sensitivity"
  x <- fread(file.path(path, "distance_date_effects.tsv"))[
      gene_set == "intergenic" & exclusion %in% c("excl_ctrl_me3_and_diffbind_ub", "quiet_only_no_diffbind"),
      .(date, set = ifelse(exclusion == "quiet_only_no_diffbind", "quiet_only", "panelB_set"),
        distance, log2_change = log2_mut_ctrl)]
  checks[[label]] <- check_columns(distance("date_changes.tsv")[start_rule == label], x,
          paste(label, "all intergenic dates"), c("date", "set", "distance"), tolerance = 1e-12)
}

# Check the historical count input and every assayed decile against a
# separate qcut reduction from the old table. The historical helper is
# used only here. It provides the original pandas tie decisions.
ti <- "investigations/temporal_order/results"
source_values <- function(name) as.data.table(archive_table("9f8c747", file.path(ti, name)))
peaks <- source_values("peak_counts.tsv.gz")
libs <- source_values("libraries.tsv")[age == "adult"]
effects <- source_values("element_effects.tsv.gz")
stopifnot(all(effects$base_ok %in% c("True", "False")))
effects[, base_ok := as.logical(base_ok)]
checks$support <- check_columns(activity("element_support.tsv.gz"), effects, "peak exclusions", "id", "base_ok")
current <- fread("22_ubiquitin/tables/temporal/peak_counts.tsv.gz")
checks$raw <- check_columns(current, peaks, "adult peak measurements", "id", libs$name)
checks$libraries <- check_columns(activity("samples.tsv"), libs, "adult readable depths",
                  "name", c("mark", "age", "genotype", "date", "readable_total"))
roster <- activity("samples.tsv")
selected <- metadata[public_name %in% roster$name, .(name = public_name, run_accession, sex,
                   collection_date, birth_date, age_in_days = age)]
checks$sample_meta <- check_columns(roster, selected, "collection metadata", "name")
np <- reticulate::import("numpy", convert = FALSE)
pd <- reticulate::import("pandas", convert = FALSE)
visible <- effects[base_ok == TRUE, id]
assigned <- activity("assigned_deciles.tsv.gz")[version == "original"]
for (day in sort(unique(libs[mark == "ac", date]))) {
  g <- libs[mark == "ac" & genotype == "ctrl" & date == day]
  ids <- g$name
  x <- as.matrix(peaks[match(visible, id), ..ids])
  m <- sweep(x + .5, 2, g$readable_total, "/") * 1e6
  level <- np$log2(np$mean(m, axis = 1L))
  decile <- array_from_file(pd$qcut(level, 10L, labels = FALSE)) + 1L
  checks[[day]] <- check_columns(assigned[as.character(level_date) == day],
           data.frame(id = visible, decile, value = array_from_file(level)), paste("qcut", day),
           "id", tolerance = 1e-12, exact = "decile")
}
mean_curves <- activity("curves.tsv")[version == "original"]
first <- fread(file.path(prior, "panelD_check.tsv"))
first[, variant := sub("^ub_", "", sub("^as_published$", "published", variant))]
checks$first <- check_columns(mean_curves, first, "first review variants",
                                 c("variant", "decile"), tolerance = 1e-12)
checks$followup <- check_columns(mean_curves, fread(file.path(second, "v_fc3_panelD.tsv")),
          "repeated variants", c("variant", "decile"), tolerance = 1e-12)
checks$dated <- check_columns(activity("slope_by_date.tsv")[version == "original"],
  fread(file.path(second, "v_fc3_panelD_by_date.tsv")), "date-specific endpoints",
  c("level_date", "ub_date"), tolerance = 1e-12)
txt <- readLines(file.path(second, "logs/v_fc3_panelD.log"))
slopes <- grep("decile10 - decile1 =", txt, value = TRUE)
checks$slopes <- check_columns(activity("endpoints.tsv")[version == "original", .(variant, slope = round(slope, 4))],
  data.frame(variant = sub(":.*$", "", slopes), slope = as.numeric(sub("^.*= ", "", slopes))),
  "slopes reported", "variant")
excess <- grep("^level split [0-9]", txt, value = TRUE)
checks$excess <- check_columns(activity("excess_slope.tsv")[version == "original",
                            .(level = as.character(level_date), difference = round(relative_slope, 4))],
     data.frame(level = substr(excess, 13, 22), difference = as.numeric(sub("^.*= ", "", excess))),
     "shared-date excess", "level")
component <- activity("overlap_contribution.tsv")[version == "original"]
stopifnot(round(component$additional, 3) == .019, round(component$component, 3) == .002)
print(assigned[, .(available = .N, internal_ties = sum(at_upper & decile < 10)), by = level_date])
write_comparisons(checks, "94q0506.tsv")
