# 02_chromatin_signals/section_02a_tracks.R
# Which chromatin tracks represent individual libraries, pilots or references?
# Unit: one named BigWig file with a stage, assay and sample assignment.
# Inputs: numbered plotting files, P12 sample sheets and lab normalization trees.
# Outputs: 02_chromatin_signals/tables/chromatin_tracks.tsv and reference_identity.tsv
# Working directory: research/R
# Rscript 02_chromatin_signals/section_02a_tracks.R

suppressPackageStartupMessages(library(dplyr))
roots <- c(repos = Sys.getenv("BAP1_REPOS", "/data2/codex/repos"),
           labplots = Sys.getenv("LAB_PLOTS", "/data/rs_256/genomewide_plots"),
           labnorm = Sys.getenv("LAB_NORM", "/media/rs_256/normalization"),
           data2 = Sys.getenv("LAB_2", "/data2/rs_256"))
tables <- "02_chromatin_signals/tables"
dir.create(tables, showWarnings = FALSE, recursive = TRUE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "4"))
conditions <- c("ctrl", "mut")

# 1. A file pattern must resolve to exactly one physical track. Preserve the
# original name even when a later check questions its apparent genotype.
track <- function(stage, mark, genotype, batch, replicate, root, pattern,
                  role = "primary", note = "") {
  path <- Sys.glob(file.path(roots[root], pattern))
  if (length(path) != 1) stop(pattern, " matched ", length(path), " files")
  data.frame(track = paste(stage, mark, genotype, batch, replicate, sep = "_"),
             stage, mark, condition = genotype, batch = as.character(batch),
             replicate, role, note, root, relative = substring(path, nchar(roots[root]) + 2),
             path, size = file.size(path), row.names = NULL)
}

# 2. Numbered files for adult H2AK119ub, H3K27ac, H3K27me3 and ATAC.
# A plotting file with no number is tested separately below.
adult_marks <- c(ub = "H2AK119ub", ac = "H3K27ac", me3 = "H3K27me3", atac = "ATAC")
n_files <- c(ub = 6, ac = 5, me3 = 4, atac = 6)
numbered <- list()
for (mark in names(adult_marks)) {
  for (gt in conditions) {
    label <- if (mark %in% c("ub", "ac")) tools::toTitleCase(gt) else gt
    for (i in seq_len(n_files[mark])) {
      file <- paste0(adult_marks[mark], label, i, ".bw")
      numbered[[file]] <- track("adult", mark, gt, "all", i, "labplots", file,
        note = "Numbered adult plotting track. Full batch identity unverified.")
    }
  }
}
adult <- bind_rows(numbered)
print(adult %>% count(mark, condition))

# 3. P12 assays keep both batches separate, even when the replicate number
# repeats. The sample sheets were prepared on another machine.
sheet_dir <- file.path(roots["repos"], "early-modality/data")
ub <- read.delim(file.path(sheet_dir, "k119ub_p12_samples.tsv"), comment.char = "#")
k27 <- read.delim(file.path(sheet_dir, "p12_h3k27_samples.tsv"), comment.char = "#")
ub$mark <- "H2AK119ub"
p12 <- bind_rows(ub, k27)
early_files <- lapply(seq_len(nrow(p12)), function(i) {
  s <- p12[i, ]
  code <- names(adult_marks)[match(s$mark, adult_marks)]
  file <- file.path(if (code == "ub") "sdsc/bigwigs/k119ub" else "early-tp", basename(s$bigwig))
  track("P12", code, c(Control = "ctrl", Mutant = "mut")[s$condition],
        s$batch, s$replicate, "repos", file,
        note = if (code == "ub") "k119ub_p12_samples.tsv" else "p12_h3k27_samples.tsv")
})
print(bind_rows(early_files) %>% count(mark, condition, batch))

# 4. The H2A.Z series retains the lab's 'early' label. For K36, pair four
# of me2 is a sensitivity analysis because index 21 / S8 is named ctrl4
# twice at submission. The assignment is checked with the donor sheets.
variants <- c(z = "H2AZ", zac = "H2AZac", zub = "H2AZub")
z_dir <- "genomewide_plots/260204_ap_bap1_normalized-control-mutant-late"
z_early <- "genomewide_plots/H2Az_early_genotype_bws/*"
other <- list()
for (gt in conditions) {
  for (code in names(variants)) {
    for (age in c("early", "adult")) {
      n <- if (age == "early") 4L else if (code == "z") 5L else 6L
      for (i in seq_len(n)) {
        file <- sprintf("sorted_%s_%s_%d_%s_aligned_reads.bam_norm_rnorm.bw",
                        variants[code], gt, i, if (age == "early") "early" else "late")
        path <- file.path(if (age == "early") z_early else z_dir, file)
        other[[file]] <- track(age, code, gt, "all", i, "data2", path)
      }
    }
  }
  for (code in c("k36me2", "k36me3")) {
    for (i in 1:6) {
      index <- 2 * i - (gt == "ctrl") + 13 * (code == "k36me3")
      file <- sprintf("sorted_260221*H3K36me%s_S%d_*rnorm.bw", substr(code, 6, 6), index)
      ambiguous <- code == "k36me2" && index == 8
      pair4 <- code == "k36me2" && i == 4
      row <- track("adult", code, gt, "main", i, "labnorm", file,
                   if (pair4) "sensitivity" else "primary",
                   if (ambiguous) "S8 labeled ctrl4 in filename, mut4 in normalized count matrix. Exclude pair 4 in main analysis." else "")
      expected <- if (ambiguous) "ctrl4_" else paste0(gt, i, "_")
      if (!grepl(expected, row$relative, fixed = TRUE)) stop("Unexpected label in ", row$relative)
      other[[file]] <- row
    }
  }
  for (i in 1:3) {
    file <- sprintf("sorted_260810_index_%d_*%s_RING1B_*rnorm.bw", 2 * i - (gt == "ctrl"), gt)
    other[[file]] <- track("adult", "ring", gt, "main", i, "labnorm", file)
  }
  for (i in 1:2) {
    protocol <- c("PCI", "NEB")[i]
    file <- sprintf("sorted_260417*%s%d_CTCF_%s_*rnorm.bw", gt, i, protocol)
    other[[file]] <- track("adult", "ctcf", gt, protocol, i, "labnorm", file, "pilot",
                           "One of each genotype by preparation, check signal quality before use.")
  }
}

# 5. Retain the distinct P12 and P13 GST groups. A single reference file
# cannot contribute a replicate variance estimate.
gst_batches <- data.frame(stage = c("adult", "adult", "P13", "P12", "adult"),
                          label = c("P90", "adult", "P13", "P12", "adult"),
                          batch = c("250724", "250917", "260226", "260404", "260404"),
                          n = c(2, 5, 5, 2, 1))
for (gt in conditions) {
  for (j in seq_len(nrow(gst_batches))) {
    g <- gst_batches[j, ]
    optional <- g$stage == "adult" && g$batch == "260404"
    for (i in seq_len(g$n)) {
      file <- sprintf("sorted_%s*_%s_%s%d_GST-MeCP2_*rnorm.bw", g$batch, g$label, gt, i)
      other[[file]] <- track(g$stage, "gst", gt, g$batch, i, "labnorm", file,
                             if (optional) "sensitivity" else "primary",
                             if (optional) "Not in filtered adult DiffBind" else "")
    }
  }
  for (code in c("k4", "k27me1")) {
    tag <- c(k4 = "H3K4me3", k27me1 = "H3K27me1")[code]
    file <- paste0("sdsc/bigwigs/", tag, tools::toTitleCase(gt), ".bw")
    other[[file]] <- track("adult", code, gt, "proxy", 1, "repos", file,
                           "reference", "Single file of uncertain replication")
  }
}
for (i in 1:2) {
  file <- sprintf("early-tp/H3K4me3CerebellumEarly%d.bw", i)
  other[[file]] <- track("P12", "k4", "ctrl", "ref", i, "repos", file,
                         "reference", "Control reference only")
}
tracks <- bind_rows(adult, bind_rows(early_files), bind_rows(other)) %>%
  arrange(mark, stage, condition, batch, as.character(replicate))
stopifnot(!anyDuplicated(tracks$track), !anyDuplicated(tracks$path))
print(table(tracks$mark, tracks$role))
data.table::fwrite(tracks, file.path(tables, "chromatin_tracks.tsv"), sep = "\t", quote = FALSE)

# 6. Check which purported reference tracks are exact copies of individual
# libraries. Failure to match leaves the reference's composition unknown.
reference_patterns <- c("sdsc/bigwigs/*.bw", "mariner_hi-c/peaks/bws/*.bw", "sdsc/h2az/*.bw")
paths <- c(file.path(roots["repos"], reference_patterns[1]),
           file.path(roots["data2"], "hic/ref_bigwigs/*.bw"),
           file.path(roots["repos"], reference_patterns[2:3]),
           file.path(roots["labnorm"], "H2AK119ub*_*rnorm.bw"))
references <- unlist(lapply(paths, function(p) sort(Sys.glob(p), method = "radix")))
file_sha <- function(path) {
  result <- system2("sha256sum", shQuote(path), stdout = TRUE)
  if (!length(result) || !is.null(attr(result, "status"))) stop("Cannot hash ", path)
  substring(result, 1, 64)
}
track_hash <- unlist(parallel::mclapply(tracks$path, file_sha, mc.cores = workers))
ref_hash <- unlist(parallel::mclapply(references, file_sha, mc.cores = workers))
stopifnot(!anyDuplicated(track_hash), all(nchar(c(track_hash, ref_hash)) == 64L))
identity <- data.frame(path = references, size = file.size(references), sha256 = ref_hash) %>%
  left_join(data.frame(sha256 = track_hash, identical_track = tracks$track, role = tracks$role),
            by = "sha256", relationship = "many-to-one")
print(identity %>% filter(!is.na(identical_track)) %>% select(identical_track, role))
data.table::fwrite(identity, file.path(tables, "reference_identity.tsv"), sep = "\t", na = "")
data.table::fwrite(data.frame(track = tracks$track, sha256 = track_hash),
                   file.path(tables, "track_hashes.tsv"), sep = "\t")
cat("Saved", nrow(tracks), "track and", nrow(identity), "reference identities to", tables, "\n")
