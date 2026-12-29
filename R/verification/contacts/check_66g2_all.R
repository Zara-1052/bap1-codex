# Rscript verification/contacts/check_66g2_all.R
# Reconcile signal and feature matrices, including both the original pilot
# annotation joins and the DNA coverage fields for the 10 kb tiles.
source("verification/contacts/compare.R")
source("66_noncg/feature_tables.R")
folder <- "verification/contacts"
single <- file.path(folder,"66g2.tsv")
pieces <- file.path(folder,paste0("66g2_batch",1:4,"_1.tsv"))
checks <- if (file.exists(single)) fread(single) else rbindlist(lapply(pieces,fread))
stopifnot(!anyDuplicated(checks,by = c("stage","field")), nrow(checks) == 707L * 19L,
          setequal(checks$stage, paste0("chr",1:19)), all(checks$max_abs == 0), all(checks$failures == 0L))
summary <- checks[, .(n = unique(n), columns = .N, maximum = max(max_abs)), by = stage]
regions <- readRDS("66_noncg/tables/pilot_regions.rds")
new <- rbindlist(lapply(paste0("chr",1:19), function(ch)
    typed_features(read_parquet(feature_path(ch),c("row","chr","start","end","feature","nref","ncg","signal_ok")))))
stopifnot(all(new$nref >= new$ncg), all(new[feature == "tile", row] < 0L),
          !anyDuplicated(new, by = c("chr","row")))
annotated <- new[row >= 0][order(row)]
ref <- regions[feature != "K119ub_P12"]
stopifnot(identical(annotated$feature, ref$feature), all(annotated$row == ref$row),
          all(annotated$chr == ref$chr), all(annotated$start == ref$start), all(annotated$end == ref$end))
tiles <- new[feature == "tile"]
print(new[, .(n = .N, usable = sum(signal_ok)), by = feature])
cat(nrow(new), "rows,", nrow(tiles), "tiles,", nrow(new)*707, "feature cells\n")
write_precise(summary,file.path(folder,"66g2_feature_panels.tsv"))
# Check every named source recorded for the original measurements.
record <- fread("../investigations/noncg/results/panel_inputs.tsv")
record[, observed := vapply(source, function(path) digest::digest(file = path, algo = "sha256"), "")]
stopifnot(all(record$sha256 == record$observed))
write_precise(record,file.path(folder,"66g1_inputs.tsv"))
prior <- fread("66_noncg/tables/prior_section56.tsv")
log <- readLines("../investigations/noncg/logs/panel_features.log")
line <- grep("section 56 all contigs",log,value = TRUE)
stopifnot(nrow(prior) == 1L, prior$total == 202650, prior$measured == 202574, prior$up_with_nonpositive == 2726L,
          grepl(digest::digest(file = file.path(Sys.getenv("REPOS", "/data2/codex/repos"),
              "mariner_hi-c/biomodal/downstream/plots/visualizations/tables/56_mecp2_peak_annotated.tsv"),
              algo = "sha256"),line,fixed = TRUE), abs(prior$R2 - as.numeric(sub(".*R2 ","",line))) < 1e-14)
cat("Saved checks of all linked measurement fields and inputs\n")
