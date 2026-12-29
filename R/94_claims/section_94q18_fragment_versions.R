# 94_claims/section_94q18_fragment_versions.R
# Which retained inputs support the original and revised fragment counts?
# Unit    One library conversion, named path, metadata record or genome file
# Inputs  94q17 manifest edits, retained Opus fragments, review job lists and assay records
# Outputs 94_claims/tables/records/ with retained versions, sizes, checksums and missing files
# From research/R on EC2 run   Rscript 94_claims/section_94q18_fragment_versions.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
source("shared/formats.R")
out <- "94_claims/tables/records"
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
ub <- file.path(research_root, "investigations/ub_composition")
timing <- file.path(research_root, "investigations/temporal_order")
correction <- file.path(research_root, "reviews/opus_audit/fix_rerun")
fragments <- file.path(work, "retained/opus/fragments")
earlier <- file.path(work, "retained/opus/fragments_halfpair_superseded")
project <- dirname(work)
edits <- read.delim(file.path(out, "edited_lines.tsv"))
print(filter(edits, startsWith(file, "manifests/")))

# 94q18.1  Compare the jobs as a multiset before comparing output counts
# The first two job lists split one panel of 32 libraries. Duplicate jobs
# must remain visible even if the set of filenames looks complete.
jobs <- c(readLines(file.path(fragments, "jobs.txt")), readLines(file.path(fragments, "jobs2.txt")))
rerun <- readLines(file.path(correction, "results/jobs_all.txt"))
stopifnot(identical(sort(jobs, method = "radix"), sort(rerun, method = "radix")))
tasks <- data.frame(bam = sub(" .*", "", jobs), file = sub("^.* ", "", jobs),
                    occurrences = as.integer(table(jobs)[jobs]))
stopifnot(!anyDuplicated(tasks$file))
write_review(tasks, file.path(out, "fragment_jobs.tsv"))

# 94q18.2  Check every schema, accession and digest in the two releases
# The revised records include the TLEN sign so the original subset can
# be queried. Chapter 92 tests the actual fragment assignments and counts.
pq <- reticulate::import("pyarrow.parquet", convert = FALSE)
fragment_files <- function(directory) {
  files <- list.files(directory, full.names = TRUE, pattern = "[.]parquet$")
  metadata <- bind_rows(lapply(files, function(path) {
    fields <- unlist(reticulate::py_to_r(pq$read_schema(path)$names), use.names = FALSE)
    rows <- reticulate::py_to_r(pq$read_metadata(path)$num_rows)
    data.frame(file = basename(path), bytes = file.size(path), md5 = unname(tools::md5sum(path)),
               columns = paste(fields, collapse = ","), fragments = rows)
  }))
  stopifnot(setequal(tasks$file, metadata$file))
  metadata
}
releases <- bind_rows(full = fragment_files(fragments), earlier = fragment_files(earlier), .id = "release")
print(releases %>% group_by(release, columns) %>% summarise(files = n(), bytes = sum(bytes),
       observations = sum(as.numeric(fragments)), .groups = "drop"))
write_review(releases, file.path(out, "fragment_versions.tsv"))

# 94q18.3  Repeat the named-path check, including the two README suffixes
# Some original scratch paths have since been retired. A missing staging
# directory is distinct from the loss of a delivered fragment file.
inputs <- c(file.path(work, "retained/fragments"), fragments,
  file.path(work, "retained/opus/fragments_me3_adult"),
  "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi",
  file.path(project, "repos/early-modality/data/PI/adult"), "/data/rs_256/genomewide_plots",
  file.path(work, "retained/contacts/pc1_bins.parquet"),
  file.path("/media/rs_256/anjali_tests/pearson_corr", paste0("IgG_aligned_reads_", c("ctrl", "mut"), ".bw")),
  "/media/rs_256/pearson_corr/IgG_aligned_reads_ctrl.bw",
  file.path(research_root, "reviews/opus_audit/code_delegates_1/verify/results/v7_density_unit_summary.tsv"))
programs <- c(file.path(research_root, "code/opus/bam_fragments.py"),
  file.path(correction, "results/jobs_all.txt"), Sys.glob(file.path(fragments, "jobs*.txt")),
  file.path(correction, c("code/run_bam_fragments.sh", "code/validate_fragments.py", "code/run_reruns.sh",
    "code/replay_other_assays.sh", "code/level_strata_devac_leak.py", "code/compare_outputs.py",
    "verify/code/compare_reported.py", "logs/commands.log", "results/md5_fullpair_fragments.txt",
    "results/md5_halfpair_superseded_fragments.txt", "results/fragments_validation.tsv")),
  file.path(work, "scratch/opus_audit/code_main/fragments_fixed"))
earlier_paths <- c(earlier, file.path(earlier, "README.md"), file.path(earlier, "README.txt"),
  file.path(timing, "code", c("temporal.py", "level_strata.py")), file.path(ub, "code/p99_other_marks.py"),
  Sys.glob(file.path(ub, "results/superseded/p99_other_marks*.float32_swapped.tsv")))
superseded <- c(file.path(ub, c("results", "logs", "figures", "compartment"), "superseded"),
                file.path(timing, c("results", "logs"), "superseded"))
figures <- c(Sys.glob(file.path(ub, "figures/superseded/*.preaudit")),
             file.path(ub, "results/superseded", c("figure_polycomb_data.tsv.preaudit", "figure_panelD.tsv.preaudit")),
             file.path(ub, "logs/superseded", c("figure_main.log.preaudit", "figure_polycomb.log.preaudit")))
paths <- c(inputs, programs, earlier_paths, superseded, figures)
size <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  sub("\t.*", "", system2("du", c("-sh", shQuote(path)), stdout = TRUE)[1])
}
files <- data.frame(path = paths, exists = file.exists(paths), size = vapply(paths, size, ""),
  prior_files = vapply(paths, function(p) if (p %in% superseded) length(list.files(p, "[.]halfpair$")) else NA_integer_,
                       integer(1)))
print(filter(files, !exists))
write_review(files, file.path(out, "named_inputs.tsv"))

# 94q18.4  Confirm the two IgG copies are duplicates of these tracks
# A new filename cannot count as an extra biological replicate.
copies <- c(inputs[8:10], file.path(project, "repos/new/igv", c("IgGnegCtrl1.bw", "IgGnegCtrl2.bw")))
igg <- data.frame(file = copies, original_label = c("ctrl", "mut", "ctrl", "ctrl", "mut"),
                  bytes = file.size(copies), md5 = unname(tools::md5sum(copies)))
print(igg)
write_review(igg, file.path(out, "IgG_md5.tsv"))

# 94q18.5  What remains of the strain VCFs and the May RING1B series?
# The earlier availability statement refers to the named staging location.
# This is only an inventory. The separate SNP and RING1B chapters address
# biological inference and limitations of the archived files.
vcf_location <- file.path(work, "scratch/opus_audit/snp_blocks/vcf")
vcf_files <- list.files(vcf_location, full.names = TRUE)
vcf <- data.frame(type = c("VCF", "MD5"), count = c(sum(grepl("[.]vcf[.]gz$", vcf_files)),
                                                    sum(grepl("[.]md5$", vcf_files))))
ring_files <- Sys.glob("/media/rs_256/normalization/*260522*index_4[1-4]_*RING1B*")
ring <- data.frame(name = basename(ring_files), bytes = file.size(ring_files))
print(vcf)
print(ring)
write_review(vcf, file.path(out, "VCF_availability.tsv"))
write_review(ring, file.path(out, "may_RING1B.tsv"))
cat("Saved the library and file version evidence in", out, "\n")
