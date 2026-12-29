# Rscript verification/contacts/check_66q2.R
# Check every coordinate, tie, unrounded value, SHA and track checksum.
# Mean signal probes allow 1e-12 absolute for final arithmetic.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "66_noncg/tables/legacy_tracks"
prior <- "/data2/codex/work/retained/noncg/legacy"
peaks <- readRDS("66_noncg/tables/legacy56/dmr_assignments.rds")$peaks
old56 <- fread(file.path(Sys.getenv("REPOS","/data2/codex/repos"),
          "mariner_hi-c/biomodal/downstream/plots/visualizations/tables/56_mecp2_peak_annotated.tsv"),
          select = c("cg_mc_ctrl","cg_mc_mut"))
tracks <- c("mecp2","cg_mc","cg_hmc","k27me3","k27ac","k119ub","atac","k4me3","k36me3","k27me1")
selected <- strsplit(Sys.getenv("NONCG_MERGED_TRACKS",paste(tracks,collapse = ",")), ",", fixed = TRUE)[[1L]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
tests <- audit <- list()
for (mark in selected) for (condition in c("ctrl","mut")) {
    id <- paste(mark, condition, sep = "_")
    current <- readRDS(file.path(out, paste0(id,".rds")))
    keep <- current$rows
    old <- read_npz(file.path(prior,paste0(id,".npz")), keys = c("start","end","y"))
    direct <- data.table(start = peaks$Start[keep] - 1L, end = peaks$End[keep], y = current$direct)
    tests[[id]] <- check_columns(direct, as.data.table(old), id, exact = c("start","end"), tolerance = 1e-12)
    tests[[paste0(id,"_checks")]] <- check_columns(current$summary, fread(file.path(prior,paste0(id,".tsv"))),
         paste(id,"chromosomes"), "chrom", tolerance = 1e-12, exact = c("n_queries","n_intervals","size","bp_measured"))
    if (mark == "cg_mc") {
        tests[[paste0(id,"_prior")]] <- check_columns(data.table(x = current$historical), data.table(x = old56[[id]]),
                  paste(id,"56 measurements"), tolerance = 1e-12)
    }
    delta <- current$historical[keep] - current$direct
    audit[[id]] <- data.table(id, n = length(keep), missing = sum(is.na(delta)), max_abs = max(abs(delta),na.rm = TRUE),
                      above_1e_10 = sum(abs(delta) > 1e-10,na.rm = TRUE))
}
write_precise(rbindlist(audit), paste0("verification/contacts/66q2_lineages",tag,".tsv"))
write_comparisons(tests,paste0("66q2",tag,".tsv"))
