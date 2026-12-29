# Reconcile all available profiles and the 12 actually paired, comparing
# a fresh 13-profile source run with the independent counts and reduced
# R calculations. The source expected its own byte-level hashes for the
# program, Parquet grid and compressed NumPy containers.
# From research/R with BAP1_ESC_13_REPLAY pointing at a new replay,
# run Rscript verification/chromatin/check_27x13.R
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
test <- Sys.getenv("BAP1_ESC_13_REPLAY")
stopifnot(nzchar(test), dir.exists(test))
ref <- file.path(test, "study/results")
base <- "27_esc/tables/thirteen"
sha <- function(x) digest::digest(file = x, algo = "sha256")
old <- function(name) fread(file.path(ref, paste0("conway_ev_", name, ".tsv")))
new <- function(folder, name) fread(file.path(base, folder, paste0("conway_ev_", name, ".tsv")))
a <- old("available")
q <- old("qc")
stopifnot(nrow(a) == 13L, nrow(q) == 12L, identical(q$gsm, a[paired == TRUE, gsm]))
metrics <- c("mean","mouse_to_fly","control_ratio","rx","peak_fraction","peak_bp_fraction","coverage_ratio")
columns <- setdiff(names(a), c("code", "grid", "sha"))
compare_tables("27x_available", new("counts", "available"), a[, ..columns], "gsm", metrics, 1e-12, 1e-12)
compare_tables("27x_qc", new("counts", "qc"), q[, ..columns], "gsm", metrics, 1e-12, 1e-12)
grid <- file.path(test, "data/conway/windows.parquet")
stopifnot(all(a$code == sha("../investigations/polycomb/code/conway_counts.py")), all(a$grid == sha(grid)))
per_bin <- rbindlist(lapply(seq_len(nrow(a)), function(i) {
  file <- file.path(test, "data/conway/full/counts", paste0(a$gsm[i], ".npz"))
  stopifnot(a$sha[i] == sha(file))
  counts <- read_npz(file)
  r <- readRDS(file.path("27_esc/tables/counts/full", paste0(a$gsm[i], ".rds")))
  stopifnot(setequal(names(counts), colnames(r)))
  rbindlist(lapply(names(counts), function(mode) {
    stopifnot(nrow(r) == length(counts[[mode]]))
    data.table(gsm = a$gsm[i], mode, rows = nrow(r), differing = sum(r[,mode] != counts[[mode]]))
  }))
}))
fwrite(per_bin, "verification/chromatin/fields/27x_5k_counts.tsv", sep = "\t")
stopifnot(!any(per_bin$differing))
cat(sum(per_bin$rows), "count entries checked in fresh archives\n")
p <- fread("27_esc/tables/counts/conway_ev_preparation.tsv")
prepared <- merge(p, a[, .(gsm, grid_sha = grid, count_sha = sha)], by = "gsm")
compare_tables("27x_preparation", prepared, old("preparation"), "gsm")
first <- new("sampling", "integrity")
copy <- old("integrity")
# The source replay used private copies under a new path. Only the
# directory differs, and Parquet bytes and accessions must still match.
first[, path := basename(path)]
copy[, path := basename(path)]
compare_tables("27x_integrity", first, copy, "run")
compare_tables("27x_ranges", new("sampling", "ranges"), old("ranges"), c("run", "stratum", "start"))
compare_tables("27x_trim", new("sampling", "trim"), old("trim"), "run_accession",
               c("fraction_lost","fraction_adapter"), 1e-14)
# Match check_27hi.R precision for rank correlations and scalar arithmetic.
check <- function(suffix, keys, floating = character(), thresholds = list()) {
  file <- paste0("conway_ev_", suffix, ".tsv", if (suffix == "50kb_counts") ".gz" else "")
  compare_tables(paste0("27x_", suffix), file.path(base, "calibration", file), file.path(ref, file),
                 keys, floating, 1e-12, 1e-12, thresholds)
}
check("50kb_counts", c("row", "chrom", "start", "end"))
check("50kb_validation", c("gsm", "run"), "fraction")
check("scales", "gsm", c("rx","control_ratio","cpm_factor","rx_factor","dm_factor"))
pairs <- c("contrast","mark","rep","first","second")
check("levels", c(pairs,"pop","scale"), c("first_mean","second_mean","ratio","median","mean_log","q10","q90"),
      list(ratio=0,median=0,mean_log=0))
check("density", c(pairs,"pop"), c("rho","mean_first","mean_second","median_first","median_second"))
check("spike", pairs, c("first_rx","second_rx","log2_rx","fly_change","input_change"),
      list(log2_rx=0,fly_change=0,input_change=0))
check("agreement", c("type","subject","mark","pop"), "rho", list(rho=0))
stopifnot(!any(old("agreement")$mark == "tri"),
          nrow(old("scales")[mark == "tri"]) == 2L, !length(list.files(ref, "^conway_ev_joint")))
cat("The two-pair branch remains unsupported in the reduced calculation.\n")
