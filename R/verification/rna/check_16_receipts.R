# From research/R in mariner_env run   Rscript verification/rna/check_16_receipts.R
# The SRR logs preserve repeated decodes and restarts. Compare every
# recorded summary, including individual chunks, to the count markers.
# This can expose a conflicting earlier run. It cannot validate missing reads.
suppressPackageStartupMessages(library(dplyr))
study <- "../investigations/perturbation_rna"
logs <- file.path(study,"logs")
results <- file.path(study,"results")
out <- "verification/rna"
tables <- "16_external_rna/tables"
qc <- read.delim(file.path(tables,"public_alignment_qc.tsv"),check.names = FALSE)
body <- read.delim(file.path(tables,"body_count_qc.tsv"),check.names = FALSE)
manifest <- read.delim(file.path(tables,"sample_manifest.tsv"))
lengths <- read.delim(file.path(tables,"read_lengths.tsv"))

# 1. The printed records contain quoted keys, lists, string and numeric
# values only. Decode them as data, never executable expressions.
dictionary <- function(text) {
  x <- sub("^[^{]*","",text)
  text <- gsub("'","\"",x,fixed = TRUE)
  if (!jsonlite::validate(text)) stop("Malformed dictionary ",substr(x,1,120))
  jsonlite::fromJSON(text,simplifyVector = FALSE)
}
same <- function(a,b) isTRUE(all.equal(a,b,tolerance = 0,check.attributes = TRUE))
files <- list.files(logs,pattern = "^SRR[0-9]+.*[.]log$",full.names = TRUE)
receipts <- list()
for (file in files) {
  label <- sub("[_.].*$","",basename(file))
  previous <- jsonlite::fromJSON(file.path(results,"star",label,"complete.json"),simplifyVector = FALSE)
  data <- readLines(file,warn = FALSE)
  events <- grep("[{]'(pairs|pairs_checked)':",data)
  for (line in events) {
    info <- dictionary(data[line])
    chunk <- NA_integer_
    if (!is.null(info$full_qc)) {
      stopifnot(info$archive_md5 == manifest$archive_md5[
        match(label,manifest$run_accession)])
      info <- info$full_qc
      type <- "validated or reused"
      target <- previous$full_qc
    } else if (!is.null(info$pairs_checked)) {
      type <- "initial 10000"
      target <- previous$sample_qc
    } else if (!is.null(previous$full_qc$chunks)) {
      type <- "legacy range"
      chunks <- previous$full_qc$chunks
      match_chunk <- which(vapply(chunks,function(x) same(x$qc,info),logical(1)))
      if (length(match_chunk) != 1L) stop(label," chunk in ",basename(file)," line ",line)
      chunk <- match_chunk
      target <- chunks[[chunk]]$qc
    } else {
      type <- "single stream"
      target <- previous$full_qc
    }
    if (!same(info,target)) {
      print(head(all.equal(info,target,tolerance = 0)))
      stop("Changed measurement in ",basename(file)," line ",line)
    }
    receipts[[length(receipts)+1L]] <- data.frame(file = basename(file),line,run_accession = label,
      type,chunk,pairs = if (type == "initial 10000") info$pairs_checked else info$pairs,
      q30_numerators = !is.null(info$q30_bases_R1) && !is.null(info$q30_bases_R2))
  }
}
records <- bind_rows(receipts)
print(count(records,type,q30_numerators))
print(filter(records,type != "initial 10000",!q30_numerators) %>% distinct(run_accession))
stopifnot(setequal(records$run_accession,qc$run_accession),
  setequal(filter(records,type != "initial 10000",!q30_numerators)$run_accession,
           filter(lengths,!q30_numerator_saved)$run_accession))
readr::write_tsv(records,file.path(out,"16_decode_receipts.tsv"))

# 2. Each final line of intron_pairs reports all records, mapped records,
# usable ends and complete classified pairs. Compare that last quantity
# with the independent sum across the sense and opposite columns from 16d.
diagnostics <- lapply(body$run_accession,function(label) {
  lines <- readLines(file.path(logs,paste0(label,"_body.log")),warn = FALSE)
  row <- grep("^[0-9]+\\t[0-9]+\\t[0-9]+\\t[0-9]+$",lines,value = TRUE)
  stopifnot(length(row) == 1L)
  values <- as.numeric(strsplit(row,"\t",fixed = TRUE)[[1]])
  data.frame(run_accession = label,records = values[1],mapped = values[2],ends = values[3],pairs = values[4])
}) %>% bind_rows() %>% left_join(body,by = "run_accession",relationship = "one-to-one") %>%
  mutate(pair_error = pairs-intronic_deciles_sense-intronic_deciles_opposite)
stopifnot(all(diagnostics$pair_error == 0),all(diagnostics$ends >= 2*diagnostics$pairs))
readr::write_tsv(diagnostics,file.path(out,"16_pair_receipts.tsv"))

# 3. Compare all 26 completed body-count summaries, including the two
# exon checks. Permit 1e-12 for summation order in a logged correlation.
summary_lines <- unlist(lapply(list.files(logs,pattern = "[.]log$",full.names = TRUE),function(path) {
  grep("gene body and matched intronic deciles complete",readLines(path,warn = FALSE),value = TRUE)
}),use.names = FALSE)
rows <- lapply(summary_lines,function(text) {
  label <- sub(".* (SRR[0-9]+) gene body.*","\\1",text)
  splits <- strsplit(sub("^[^{]*","",gsub("np[.]float64[(]([^)]*)[)]","\\1",text)),"} {",fixed = TRUE)[[1]]
  stopifnot(length(splits) == 2L)
  values <- unlist(c(dictionary(paste0(splits[1],"}")),dictionary(paste0("{",splits[2]))))
  actual <- body[match(label,body$run_accession),]
  fields <- setdiff(names(body),c("run_accession","condition","rep"))
  stopifnot(setequal(names(values),fields[!is.na(actual[fields])]))
  difference <- as.numeric(actual[names(values)])-values
  tolerance <- ifelse(names(values) %in% c("exon_log_count_pearson","exon_total_ratio"),1e-12,0)
  data.frame(run_accession = label,field = names(values),reported = values,difference,tolerance)
})
comparison <- bind_rows(rows)
readr::write_tsv(comparison,file.path(out,"16_body_receipts.tsv"))
stopifnot(length(summary_lines) == 26L,setequal(comparison$run_accession,body$run_accession),
          all(abs(comparison$difference) <= comparison$tolerance))
cat(nrow(comparison),"fields checked for",nrow(diagnostics),"FANS libraries.\n")

# 4. The original stage review caught a field name mismatch before
# estimating any gradients. Reproduce the missing lookup and trace the
# replacement to each library's sum over genes that passed filtering.
paths <- list.files("16_external_rna/models",pattern = "_normalization[.]tsv$",recursive = TRUE,
                    full.names = TRUE)
paths <- paths[grepl("/body/",paths,fixed = TRUE)]
normalization <- lapply(paths,function(path) {
  counts <- read.delim(path,quote = "",check.names = FALSE)
  old <- counts[["library_size_after_filter",exact = TRUE]]
  sample_fit <- readRDS(sub("_normalization.tsv$","_fit.rds",path))$dge
  measured <- colSums(sample_fit$counts)
  stopifnot(is.null(old),identical(names(measured),counts$run_accession))
  x <- counts$filtered_assigned_fragments*counts$norm_factor
  independent <- measured*sample_fit$samples$norm.factors
  data.frame(file = path,accession = counts$run_accession,old_found = !is.null(old),
    filtered = counts$filtered_assigned_fragments,measured,
    raw = counts$raw_assigned_fragments,effective_size = x,error = x-independent)
}) %>% bind_rows()
stopifnot(all(normalization$filtered == normalization$measured),
          all(abs(normalization$error) < 1e-12*normalization$effective_size))
readr::write_tsv(normalization,file.path(out,"16_depth_names.tsv"))
cat(nrow(normalization),"body-model normalizations recovered by filtered_assigned_fragments.\n")

# 5. The test of cancellation preserves the group sizes and resulting
# interval only. Check that the common weight is zero and the interval
# is centered. Its endpoints can imply a standard error but cannot
# reconstruct the unsaved scores. check_17h_examples.R uses real scores.
logged <- readLines(file.path(logs,"shared_control_implementation_check.log"))
reported <- dictionary(gsub("np[.]float64[(]([^)]*)[)]","\\1",logged))
reported <- as.data.frame(reported)
reported$shared_weight <- with(reported,1/n_control_b-1/n_control_a)
reported$center_error <- with(reported,(ci_low+ci_high)/2-effect)
reported$implied_se <- with(reported,(ci_high-ci_low)/(2*qt(.975,welch_df)))
stopifnot(reported$shared_weight == 0,abs(reported$center_error) < 1e-12,
          reported$n_shared_control == 2L,reported$implied_se > 0)
print(reported)
readr::write_tsv(reported,file.path(out,"16_shared_record.tsv"))

