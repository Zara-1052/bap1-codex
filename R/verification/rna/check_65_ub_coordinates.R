# Rscript verification/rna/check_65_ub_coordinates.R (mariner_env).
# Source algorithms rerun on the archived staged BEDs. The first-base
# adjustment is the only change. Keep the existing 65w numerical limits.
source("verification/rna/overlap_checks.R")
folder <- file.path(dirname(placement),"coordinates")
keys <- read_o("matched_rows.tsv.gz",folder)
adult <- subset(keys,group=="GenoLate")
bed <- read_o("full_peak_keys.tsv.gz","92_provenance/tables/overlay")
bed <- subset(bed,autosomal & in_bed)
bed$label <- ifelse(bed$overlay_cls=="invariant","other",
                   ifelse(bed$overlay_cls=="down","dn","up"))
bed$bed_start <- bed$corrected_start
bed$source_index <- bed$test_row-1L
fields <- c("chrom","start","end","bed_start","label","source_index")
check(adult[fields],bed[fields],"92o1 adult overlay identities",key=fields[1:3])
omitted <- read_o("omitted_401.tsv",folder)
stopifnot(nrow(omitted)==89L,all(omitted$raw_mask),all(omitted$bed_mask))
id <- c("study","geometry","query","target")
figures <- read_o("expected_counts.tsv",folder)
results <- read_o("changes.tsv",folder)
variants <- c("adult_full","ub_reports")
for (variant in variants) {
  here <- file.path(folder,variant)
  ref <- file.path(placement_refs,variant)
  for (family in c("S1G_candidate_fullpeak","H2AZ_fullpeak","H2AZ_summit")) {
    support <- read_o(paste0(family,"_supported.tsv.gz"),here)
    widths <- readRDS(file.path(here,paste0(family,"_widths.rds")))
    for (name in unique(support$query)) {
      tag <- paste(family,name,sep="_")
      source <- read_o(paste0(tag,"_records.tsv.gz"),ref)
      check(support[support$query==name,names(source)],source,
            paste(variant,tag,"coordinates, support and counts"))
      source <- read_o(paste0(tag,"_mass.tsv.gz"),ref)
      actual <- do.call(rbind,lapply(unique(source$target),function(t)
          data.frame(target=t,widths[[paste(name,t,sep=".")]])))
      check(actual[names(source)],source,paste(variant,tag,"width mass"))
    }
  }
  expected <- read_o("pair_expectations.tsv",ref)
  expected$reverses <- with(expected,(pairs-legal_expected)*(pairs-prefix_expected)<0)
  expected$informative <- with(expected,pairs>=10 & legal_expected>=10 & prefix_expected>=10)
  expected$legal_excess <- with(expected,pairs-legal_expected)
  x <- results[results$variant==variant,]
  x$archived_n <- x$unmasked
  x$archived_hits <- x$all_pairs
  check(x[names(expected)],expected,paste(variant,"analytical expectations"),key=id,
       atol=1e-10,rtol=1e-10,signed="legal_excess")
  for (name in c("draws.tsv.gz","simulated.tsv","position_hashes.tsv")) {
    source <- read_o(name,ref)
    actual <- read_o(name,here)
    check(actual[names(source)],source,paste(variant,name),atol=1e-10,rtol=1e-10)
  }
  example <- figures[figures$variant==variant,]
  source <- merge(expected[expected$geometry=="fullpeak",],
          read_o("simulated.tsv",ref)[c("study","query","target","low","high")],
          by=c("study","query","target"))
  source <- merge(source,example[id],by=id)
  fields <- c(id,"n","pairs","legal_expected","prefix_expected","low","high")
  stopifnot(nrow(example)==7L)
  check(example[fields],source[fields],paste(variant,"plot data"),key=id,
        atol=1e-10,rtol=1e-10)
}
save_checks("ub_coordinates")
