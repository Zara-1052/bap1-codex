# Rscript verification/contacts/check_94q3940.R
# Require exact source IDs, counts, line references and access assignments.
# Use 1e-11 absolute for floating sums or derived percentages in full precision.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
fresh <- function(folder,name) fread(file.path("94_claims/tables",folder,paste0(name,".tsv")))
new <- function(name) fresh("final",name)
records <- function(name) fresh("records",name)
trace <- "../investigations/ub_composition/lab_trace/results"
prior <- function(sheet) fread(file.path(trace,paste0(sheet,".tsv")))
checks <- list()
tagged <- readLines("../investigations/ub_composition/logs/build_labels.log")
totals <- rbindlist(lapply(tagged,function(line) {
  parts <- strsplit(sub("[}].*$","",sub("^.*[{]","",line)),", ")[[1]]
  data.table(cls = gsub("'","",sub(":.*","",parts)),
      bins = as.integer(sub("^.*: ","",parts)))
}))
sums <- totals[, .(bins = sum(bins)), by = cls]
sums[, `:=`(autosomal_percent = 100 * bins / sum(bins),
           readable_percent = fifelse(cls == "unreadable", NA_real_, 100 * bins / sum(bins[cls != "unreadable"])))]
checks$territory <- check_columns(new("territory_classes"), sums, "all territory counts", "cls",
   tolerance = 1e-11, exact = "bins")
dna <- fread("../investigations/masking/results/sequence.tsv")[chrom %in% paste0("chr",1:19)]
bases <- dna[, .(bases = sum(length), N_lab = sum(N_historical), N_initial = sum(N_full),
                 N_added = sum(additional_N), rounded_bins = sum((length+49)%/%50))]
bases[, `:=`(unreadable = sums[cls == "unreadable",bins], N_percent = 100*N_lab/bases,
           extra_percent = 100*N_added/bases)]
bases[, unreadable_percent := 100 * unreadable / rounded_bins]
checks$mask <- check_columns(new("territory_masking"),bases,"bases and bins",
     tolerance = 1e-11, exact = c("bases","N_lab","N_initial","N_added","rounded_bins","unreadable"))
folder <- "/media/rs_256/normalization/master_files"
manual <- fread(file.path(folder,"manual.mask.ultimate.bed"))
steps <- readLines(file.path(folder,"backup_backupnormalization.r"))
checks$file <- check_columns(new("mask_counts"),data.table(mentioned_peaks = 271L, mask_rows = nrow(manual),
       summed_width = sum(manual$V3 - manual$V2), distinct_rows = nrow(unique(manual))),
     "Methods line 499 and manual intervals")
stopifnot(all(new("methods_arguments")$present), all(new("methods_arguments")$line == 499L))
checks$steps <- check_columns(new("percentile_steps"), data.table(line = c(66,72,122,126,160)),
   "active percentile operations", fields = "line")
stopifnot(all(mapply(grepl, c("rowSums", "manual.mask","quantile","z/z","round"),
  steps[new("percentile_steps")$line], fixed = TRUE)))
inputs <- prior("quantiles")[type == "input"]
results <- merge(inputs,prior("factors"),by = "lib")
results[, final_multiplier := lab_rule_1_over_nf]
results[, change_percent := 100 * (final_multiplier - 1)]
results[, within_ten := abs(change_percent) < 10]
checks$last <- check_columns(new("last_normalization"),results,"final scaling pass", "lib",
   fields = names(new("last_normalization")),tolerance = 1e-11, exact = c("n_bins_kept","within_ten"))
dates <- prior("offset_summary")
dates <- dates[, .(date, mean_log_offset = lab_offset_log2_total_rnorm,
  final_offset = -`final_run_nf_ratio_log2(inputs 5/6 only RPKM)`)]
dates[, `:=`(percent_lower = 100 - 100 * 2^mean_log_offset, final_percent = 100 - 100 * 2^final_offset)]
checks$dates <- check_columns(new("lab_total_shift"),dates,"cumulative versus final scaling","date",tolerance = 1e-11)
tails <- prior("threshold_fractions")[type == "rnorm",.(libraries = .N,
   gain_share = mean(f_ub_up),domain_share = mean(f_me3_only),
   pooled_gain = weighted.mean(f_ub_up,n_bins)),by = .(selection,genotype)]
checks$tail <- check_columns(new("percentile_territory")[coordinates == "earlier"], tails,
      "upper-tail composition",c("selection","genotype"),tolerance = 1e-11,exact = "libraries")

# Independent ID extraction from the original note. Sum the plain
# PubMed tags on each line and count the dissertation by document ID.
note <- readLines("../literature/opus_novelty.md")
fragment <- strsplit(note, "PMID ", fixed = TRUE)
slices <- rbindlist(lapply(seq_along(fragment), function(i) {
  if (length(fragment[[i]]) < 2L) return(NULL)
  text <- fragment[[i]][-1]
  ids <- sub(" .*$", "", text)
  access <- ifelse(grepl("^[0-9]+ [F]",gsub("\\[","",text)), "F",
     ifelse(grepl("^[0-9]+ [A]",gsub("\\[","",text)), "A",
       ifelse(grepl("^[0-9]+ [S]",gsub("\\[","",text)), "S","summary")))
  data.table(line = i, pmid = ids, id = paste("PMID",ids), access)
}))
other <- grep("eScholarship 1fs7m0hn",note,fixed = TRUE)
slices <- rbind(slices,data.table(line = other, pmid = NA_character_, id = "eScholarship 1fs7m0hn", access = "S"))
checks$first <- check_columns(records("novelty_sources"), slices,"first reading list","id")
norm <- fread("../reviews/opus_audit/norm_literature/references.tsv",quote = "", na.strings = c("NA",""))
norm[, also_earlier := !is.na(pmid) & pmid %in% slices$pmid]
checks$second <- check_columns(records("normalization_overlap"), norm,"second reading list","id",
  fields = c("pmid","access_tier","also_earlier"))
totals <- records("source_totals")
stopifnot(totals$novelty == 42, totals$opened == 40, totals$searched_full == 10,
          totals$normalization == 54, totals$total_by_id == 79L)
write_comparisons(checks,"94q3940.tsv")
