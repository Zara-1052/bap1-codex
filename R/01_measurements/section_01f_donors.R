# 01_measurements/section_01f_donors.R
# Which DNA assays use the same mice, and what does the stage label mean?
# Unit: one mouse tag within a pool. Each pool contributes one observation.
# Inputs: DUET QC, shallow WGBS identities, pooling and submission workbooks,
# the transcribed P12 lineup, rename script and measured deep EM library key.
# Outputs: 01_measurements/tables/{P12_evoC,adult_evoC,deep_EM_evoC,records}.tsv
# Working directory: research/R
# Rscript 01_measurements/section_01f_donors.R

suppressPackageStartupMessages(library(dplyr))
tables <- "01_measurements/tables"
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
records <- Sys.getenv("RECORDS", "/data2/codex/work/downloads/lab_records")
early_file <- "../investigations/cohorts/early_source.tsv"
image_file <- "../investigations/cohorts/lineup.png"
deep_file <- "../investigations/noncg/results/deep_meta.tsv"
libraries <- readRDS(file.path(tables, "library_qc.rds"))
pilot <- read.delim(file.path(tables, "wgbs_samples.tsv"))
sheet <- function(id, range, tab = 1) {
  # Fixed cell addresses preserve the original row numbers, including blanks.
  as.matrix(readxl::read_excel(file.path(records, paste0(id, ".xlsx")), sheet = tab,
      range = range, col_names = FALSE, col_types = "text", trim_ws = FALSE, .name_repair = "minimal"))
}
day <- function(encoded) as.Date(as.character(encoded), "%y%m%d")

# 1. Check every P12 label against the submitted pool. Earlier collection
# plans only cover two dissection dates, so keep the other rows visible.
lineup <- read.delim(early_file)
early_mix <- sheet("F0BUMJ4KRJ7", "A1:C15")
mixture <- data.frame(pool = gsub(" ", "_", sub("^260825 evoC Bap1 P12 ", "", early_mix[7:14, 3])),
                      mix_row = 7:14)
p12 <- lineup %>%
  mutate(days_dates = as.integer(day(dissection) - day(DOB)), age_label = "P12",
         sample_id = paste0("evoC-Bap1-P12-", gsub("_", "-", pool))) %>%
  left_join(select(libraries, sample_id, sex, condition), by = "sample_id", relationship = "many-to-one") %>%
  left_join(mixture, by = "pool", relationship = "many-to-one") %>% mutate(checked_plan = "")
expected <- paste(ifelse(p12$condition == "control", "ctrl", "mut"), toupper(substr(p12$sex, 1, 1)))
stopifnot(!anyDuplicated(p12$mouse_label), all(table(p12$pool) == 3L),
          setequal(p12$sample_id, libraries$sample_id[libraries$stage == "P12"]),
          all(!is.na(p12$mix_row)), all(sub(" [0-9]+$", "", p12$mouse_label) == expected),
          all(sub("_[0-9]+$", "", p12$pool) == gsub(" ", "_", expected)))
for (id in c("F0BKH8XRV09", "F0BKDBMSUMU")) {
  plan <- sheet(id, if (id == "F0BKH8XRV09") "A1:I10" else "A1:I12")
  visit <- which(p12$dissection == as.integer(plan[3, 3]))
  ix <- match(p12$mouse_label[visit], plan[, 6])
  stopifnot(!anyNA(ix), !anyDuplicated(ix), all(plan[ix, 9] == p12$DOB[visit]),
            all(plan[ix, 5] == paste0("Bap1-Math1-", p12$cage_suffix[visit])))
  p12$checked_plan[visit] <- id
}
print(count(p12, days_dates, checked_plan))
print(p12 %>% filter(days_dates != 12) %>% select(mouse_label, sample_id, DOB, dissection))
print(table(p12$dissection, p12$pool))

# 2. The second adult batch has a separate preparation record. Preserve
# the double spaces in female submissions when rebuilding the FASTQ stem.
plan <- sheet("F0AGK1KLUN9", "A1:D6")
pooling <- sheet("F0AGSQS8HLL", "A1:L32")
mix <- sheet("F0AKZLD75GS", "A1:C11")
manifest <- sheet("F0ALCHP2J2D", "A1:B30")
rename_file <- file.path(repos, "mariner_hi-c/biomodal/upstream/rename_batch2.sh")
rename_text <- paste(readLines(rename_file), collapse = "\n")
stopifnot(all(plan[2:6, ] == pooling[2:6, 1:4]))
adult_qc <- libraries %>% filter(stage == "adult")
groups <- data.frame(sex = c("M", "M", "F", "F"), gt = rep(c("ctrl", "mut"), 2))
members <- list()
for (j in 1:4) {
  gt <- groups$gt[j]
  sx <- groups$sex[j]
  label <- paste("evoC-Bap1", gt, sx, sep = "-")
  submitted <- manifest[26 + j, 1]
  stem <- gsub(" ", "_", submitted)
  stopifnot(submitted == mix[6 + j, 3], manifest[26 + j, 2] == "CJFevo3",
            gsub(" +", " ", submitted) == paste("260311 evoC Bap1", gt, sx),
            tolower(pooling[3, j]) == tolower(paste("evoc", sx, gt, sep = "_")))
  batch2 <- paste0(label, "-B2")
  for (mate in 1:2) {
    suffix <- sprintf("_S%d_L004_R%d_001.fastq.gz", j, mate)
    at <- as.integer(regexpr(paste0(stem, suffix), rename_text, fixed = TRUE))
    stopifnot(at > 0, grepl(paste0(batch2, suffix), substr(rename_text, at, at + 139), fixed = TRUE))
  }
  pair <- adult_qc[match(c(label, batch2), adult_qc$sample_id), ]
  stopifnot(all(pair$batch == 1:2), all(startsWith(pair$sex, tolower(sx))),
            all(pair$condition == c(ctrl = "control", mut = "mutant")[gt]))
  tags1 <- as.integer(strsplit(pair$mice_pooled[1], "-", fixed = TRUE)[[1]])
  tags2 <- as.integer(pooling[4:6, j])
  k <- match(tags2, pooling[21:32, 3]) + 20L
  # DNA mass is concentration times volume. These are nominal input
  # proportions. Actual representation after library preparation is unknown.
  concentration <- as.numeric(pooling[10 + j, 7:9])
  volume <- as.numeric(pooling[10 + j, 10:12])
  mass <- concentration * volume
  stopifnot(!anyNA(k), all(pooling[k, 2] == paste(gt, sx)), all(pooling[k, 1] == sx),
            all(as.numeric(pooling[k, 7]) == concentration), pooling[10 + j, 5] == "3",
            all(abs(mass - as.numeric(pooling[10 + j, 6])) < 0.1))
  members[[label]] <- data.frame(tag = tags1, condition = gt, sex = sx, sample = label,
                                 batch = 1L, source = "evoC summary CSV")
  members[[batch2]] <- data.frame(tag = tags2, condition = gt, sex = sx, sample = batch2,
    batch = 2L, source = "F0AGSQS8HLL", pool_column = j, pool_row = 4:6, manifest = "F0ALCHP2J2D",
    manifest_row = 26 + j, raw_prefix = stem, nominal_fraction = mass / sum(mass))
}
adult <- bind_rows(members)
stopifnot(nrow(adult) == 24, !anyDuplicated(adult$tag), all(table(adult$sample) == 3))
print(range(100 * adult$nominal_fraction, na.rm = TRUE))

# 3. Which shallow pilots and K36 preparations use these tags? Retain the
# two marks' independent record fields for the detailed check in 02c.
k3 <- sheet("F0AGU51MFU1", "H3:K14")
k2 <- sheet("F0AGU51MFU1", "J3:M14", 2)
stopifnot(all(k3 == k2))
adult$pilot <- pilot$sample_id[match(adult$tag, as.integer(sub(".*_", "", pilot$sample_id)))]
adult$both_K36 <- adult$tag %in% k3[, 3]
pilot_rows <- adult %>% filter(!is.na(pilot))
stopifnot(nrow(pilot_rows) == 4, all(sub("_.*", "", pilot_rows$pilot) == pilot_rows$condition),
          all(adult$both_K36 == (adult$batch == 2L)))
print(pilot_rows %>% select(tag, sample, pilot, both_K36))

# 4. Deep EM-seq has a distinct library name. Check the combination sheet,
# the QC identifiers and the FASTQ map before joining to the pooled cohort.
em_record <- sheet("F0BDTQCUE2V", "B12:I35", "260629_R1")
combined <- sheet("F0BDTQCUE2V", "C22:C45", "R1_samplescombining")
stopifnot(all(em_record[, 5] == combined[, 1]))
em <- data.frame(em_label = em_record[, 1], condition = em_record[, 2], sex = em_record[, 3],
                 tag = as.integer(em_record[, 5]), dob = day(em_record[, 7]),
                 batch = as.integer(em_record[, 8]), em_row = 12:35) %>%
  mutate(em_sample = paste0(condition, "_", sex, batch))
stopifnot(all(table(em$em_label) == 3), !anyDuplicated(em$tag),
          all(em$em_label == paste0("260629_emseq_", gsub("_", "", em$em_sample))))
em_qc <- read.delim(deep_file)
deep <- em %>%
  left_join(adult, by = c("tag", "condition", "sex", "batch"), relationship = "one-to-one") %>%
  left_join(select(em_qc, sample_id, genotype, sex, library),
            by = c(em_sample = "sample_id", condition = "genotype", "sex"), relationship = "many-to-one") %>%
  select(tag, dob, condition, sex, batch, sample, em_row, em_sample, library, pilot, both_K36)
unassigned <- deep %>% filter(is.na(library) | is.na(sample))
if (nrow(unassigned)) stop("Unlinked EM donor ", unassigned$tag[1])
map_file <- file.path(repos, "emseq-repo/scripts/submit_mch_pipeline.sh")
map <- paste(readLines(map_file), collapse = "\n")
stopifnot(all(vapply(deep$library, grepl, TRUE, x = map, fixed = TRUE)),
          all(mapply(function(n, lib) grepl(n, lib, fixed = TRUE), deep$em_sample, deep$library)),
          n_distinct(deep$library) == 8, n_distinct(deep$sample) == 8,
          nrow(distinct(deep, sample, em_sample)) == 8,
          all(deep$dob[match(k3[, 3], deep$tag)] == day(k3[, 4])))
print(count(deep, sample, em_sample, dob))

# 5. Save only the cohort fields and file identities used here.
ids <- c("F0BKH8XRV09", "F0BKDBMSUMU", "F0BUMJ4KRJ7", "F0AGK1KLUN9", "F0AGSQS8HLL",
         "F0AKZLD75GS", "F0ALCHP2J2D", "F0AGU51MFU1", "F0BDTQCUE2V", "F0AK83QRCHL", "F0AKA8QB58T")
inputs <- c(file.path(records, paste0(ids, ".xlsx")), early_file, image_file, rename_file, map_file)
checks <- data.frame(file_id = sub("[.]xlsx$", "", basename(inputs)),
                     sha256 = vapply(inputs, digest::digest, "", file = TRUE, algo = "sha256"))
data.table::fwrite(checks, file.path(tables, "records.tsv"), sep = "\t")
data.table::fwrite(p12, file.path(tables, "P12_evoC.tsv"), sep = "\t")
data.table::fwrite(adult, file.path(tables, "adult_evoC.tsv"), sep = "\t", na = "NA")
data.table::fwrite(deep, file.path(tables, "deep_EM_evoC.tsv"), sep = "\t", na = "NA")
cat("Saved three donor tables and their input identities in", tables, "\n")
