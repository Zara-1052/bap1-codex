# From research/R in cleave run   Rscript verification/rna/check_10b.R
# Re-estimation from FASTQ can move abundance. No tolerance is applied to
# changed estimates. Every target and every scalar is checked against the
# retained Salmon output. Processing, identity and input settings are exact.
source("verification/rna/check_table.R")
retained <- "/data2/codex/work/retained/rna/public_salmon"
fresh <- "10_rna/quantified"
out <- "verification/rna/requantified"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
files <- read.delim("10_rna/tables/fastq_availability.tsv")
used <- subset(files,present)
skipped <- subset(files,!present)
stopifnot(nrow(used) == 14L,all(used$stage == "adult"),nrow(skipped) == 10L,all(skipped$stage == "p12"))
tx <- read.delim("10_rna/tables/gencode_vM10_transcript_gene.tsv",quote = "")
summaries <- metadata <- list()
for (i in seq_len(nrow(used))) {
  accession <- used$accession[i]
  cat(accession,"\n")
  a <- file.path(retained,accession)
  b <- file.path(fresh,accession)
  read_json <- function(path) jsonlite::fromJSON(path,simplifyVector = TRUE)
  command_a <- read_json(file.path(a,"cmd_info.json"))
  command_b <- read_json(file.path(b,"cmd_info.json"))
  command_a$output <- command_b$output <- NULL
  stopifnot(identical(command_a,command_b),command_b$mates1 == used$mate1[i],command_b$mates2 == used$mate2[i])
  old <- read_json(file.path(a,"aux_info/meta_info.json"))
  now <- read_json(file.path(b,"aux_info/meta_info.json"))
  lib_old <- read_json(file.path(a,"lib_format_counts.json"))
  lib_now <- read_json(file.path(b,"lib_format_counts.json"))
  fixed <- c("salmon_version","samp_type","opt_type","quant_errors","num_libraries","library_types",
             "frag_dist_length","seq_bias_correct","gc_bias_correct","num_bias_bins","mapping_type",
             "keep_duplicates","num_valid_targets","num_decoy_targets","serialized_eq_classes",
             "eq_class_properties","length_classes","index_seq_hash","index_name_hash",
             "index_seq_hash512","index_name_hash512","index_decoy_seq_hash","index_decoy_name_hash",
             "num_bootstraps","num_processed","call")
  stopifnot(all(fixed %in% names(old)),identical(old[fixed],now[fixed]),
            now$num_processed == used$pair_count[i],identical(lib_old$read_files,lib_now$read_files),
            identical(lib_old$expected_format,lib_now$expected_format))
  numeric_fields <- function(x) unlist(x[vapply(x,is.numeric,logical(1))])
  old_numbers <- c(numeric_fields(old),numeric_fields(lib_old))
  new_numbers <- c(numeric_fields(now),numeric_fields(lib_now))
  stopifnot(identical(names(old_numbers),names(new_numbers)))
  metadata[[accession]] <- data.frame(accession,field = names(old_numbers),retained = unname(old_numbers),
           fresh = unname(new_numbers),difference = unname(new_numbers-old_numbers))
  previous <- data.table::fread(file.path(a,"quant.sf"),data.table = FALSE,nThread = 1)
  reestimated <- data.table::fread(file.path(b,"quant.sf"),data.table = FALSE,nThread = 1)
  stopifnot(identical(names(previous),names(reestimated)),nrow(previous) == now$num_valid_targets,
            !anyDuplicated(previous$Name),identical(previous$Name,reestimated$Name),
            identical(previous$Length,reestimated$Length),!anyNA(reestimated),!anyNA(previous))
  gene <- tx[match(previous$Name,tx$transcript_id), ]
  stopifnot(identical(gene$transcript_id,previous$Name))
  difference <- gene
  for (key in c("EffectiveLength","TPM","NumReads")) {
    x <- previous[[key]]
    y <- reestimated[[key]]
    delta <- y-x
    difference[[paste0(key,"_old")]] <- x
    difference[[paste0(key,"_new")]] <- y
    j <- which.max(abs(delta))
    summaries[[length(summaries)+1L]] <- data.frame(accession,field = key,targets = length(x),
      processed = now$num_processed,mapped_old = old$num_mapped,mapped_new = now$num_mapped,
      inferred = now$library_types,settings_match = TRUE,changed = sum(delta != 0),
      old_zero_new_nonzero = sum(x == 0 & y != 0),new_zero_old_nonzero = sum(y == 0 & x != 0),
      rounded_changed = sum(round(x) != round(y)),median_abs = median(abs(delta)),
      max_abs = abs(delta[j]),transcript = gene$transcript_id[j],symbol = gene$gene_symbol[j],old = x[j],new = y[j])
  }
  changed <- with(difference,EffectiveLength_old != EffectiveLength_new | TPM_old != TPM_new | NumReads_old != NumReads_new)
  readr::write_tsv(difference[changed, ],file.path(out,paste0(accession,"_changed.tsv.gz")),num_threads = 1)
}
summary <- do.call(rbind,summaries)
details <- do.call(rbind,metadata)
readr::write_tsv(summary,"verification/rna/10b.tsv")
readr::write_tsv(details,"verification/rna/10b_metadata.tsv")
print(subset(summary,field == "NumReads"))
print(table(details$field[details$difference != 0]))
cat(nrow(used),"adult libraries from local reads,",nrow(skipped),"early libraries supplied\n")
