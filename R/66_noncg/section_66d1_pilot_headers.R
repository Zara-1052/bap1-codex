# 66_noncg/section_66d1_pilot_headers.R
# Do both chemistry releases cover the same named pilot animals and reference?
# Unit  a source track and its matching laboratory export log
# Inputs  four EM-seq and four WGBS BigWigs, logs, mm10 FASTA index
# Outputs  66_noncg/tables/{pilot_inputs.tsv,pilot_header_counts.rds}
# Working directory  research/R. Rscript 66_noncg/section_66d1_pilot_headers.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/pilot_sites.R")
setDTthreads(1L)
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
tracks <- file.path(repos, "sdsc/noncg_bigwigs/bigwigs")
logs <- file.path(repos, "mariner_hi-c/biomodal/non_cg_analysis/bigwigs/logs")
reference <- file.path(Sys.getenv("WORK", "/data2/codex/work"), "reference_data/mm10.fa")
out <- "66_noncg/tables"
sizes <- fread(paste0(reference, ".fai"), header = FALSE)
bp <- setNames(sizes$V2, sizes$V1)
reader <- reticulate::import("pyBigWig", convert = FALSE)
stat <- reticulate::import("os", convert = FALSE)$stat
py_string <- reticulate::import_builtins(convert = FALSE)$str

# 66d1.1  Link observations to mice explicitly, including the two mutants
# whose numeric order does not match acquisition order in every experiment.
sources <- expected <- list()
for (track in pilot_tracks) {
    method <- sub("_.*", "", track)
    mouse <- sub("^[^_]+_", "", track)
    path <- file.path(tracks, method, paste0(mouse, ".nonCG.bw"))
    i <- match(mouse, pilot_mice) - 1L
    log <- Sys.glob(file.path(logs, paste0(method, "_noncg_to_bedgraph_*_", i, ".out")))
    stopifnot(length(log) == 1L)
    evidence <- site_log(log, mouse, method)
    bw <- reader$open(path)
    header <- reticulate::py_to_r(bw$header())
    lengths <- unlist(reticulate::py_to_r(bw$chroms()))
    bw$close()
    stopifnot(header$nBasesCovered == evidence$total, header$minVal >= 0, header$maxVal <= 1,
              all(lengths == bp[names(lengths)]))
    sources[[track]] <- data.table(track, path, agrees_log = log, n_sites_all_chroms = evidence$total,
                        size = file.size(path), mtime_ns = reticulate::py_to_r(py_string(stat(path)$st_mtime_ns)))
    expected[[track]] <- evidence$chromosomes
}
inputs <- rbindlist(sources)
print(inputs[, .(track, n_sites_all_chroms)])
fwrite(inputs, file.path(out, "pilot_inputs.tsv"), sep = "\t")
saveRDS(list(sizes = bp, logged = expected, tracks = inputs), file.path(out, "pilot_header_counts.rds"))
cat("Saved exact source paths and whole-track counts in", out, "\n")
