# 10_rna/section_10a_samples.R
# Which nuclei contributed RNA, and what does an RNA gene identifier mean?
# Unit    One sequencing run per sample and one annotation per transcript or gene
# Input   Deposited ENA table and two NCBI XML files, local accession key, vM10 GTF
# Output  10_rna/tables/ with the run manifest, sample attributes and gene maps
# From research/R run   Rscript 10_rna/section_10a_samples.R

suppressPackageStartupMessages({
  library(dplyr)
  library(xml2)
})
deposits <- "../investigations/rna/tables"
rna_lab <- "/data2/rs_256/rnaseq/mouse"
out <- "10_rna/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_sheet <- function(x, file) {
  write.table(x, file.path(out, file), sep = "\t", quote = FALSE, na = "", row.names = FALSE)
  cat(sprintf("%s   %d rows\n", file.path(out, file), nrow(x)))
}

# 10a.1  Count pairs in each submitted run
# ENA lists pairs, not separate mates. Keep both checksums and file sizes.
# The files in the original submission can differ from SRA's normalized export.
ena <- read.delim(file.path(deposits, "public_rnaseq_fastq.tsv"), as.is = TRUE)
submitted <- read_xml(file.path(deposits, "public_rnaseq_runs.xml"))
runs <- xml_find_all(submitted, ".//RUN")
original_pair <- function(run) {
  accession <- xml_attr(run, "accession")
  mates <- xml_find_all(run, ".//SRAFile[@supertype='Original']")
  mates <- mates[order(xml_attr(mates, "filename"))]
  filenames <- xml_attr(mates, "filename")
  if (length(mates) != 2 || !all(endsWith(filenames, paste0("R", 1:2, ".fastq.gz"))) ||
      sub("R1.fastq.gz$", "", filenames[1]) != sub("R2.fastq.gz$", "", filenames[2])) {
    stop("Check mates for ", accession, "  ", toString(filenames))
  }
  data.frame(accession, read_count = as.numeric(xml_attr(run, "total_spots")),
             file1 = filenames[1], file2 = filenames[2],
             url1 = xml_attr(mates[1], "url", default = ""),
             url2 = xml_attr(mates[2], "url", default = ""),
             size1 = as.numeric(xml_attr(mates[1], "size")),
             size2 = as.numeric(xml_attr(mates[2], "size")),
             md5_1 = xml_attr(mates[1], "md5"), md5_2 = xml_attr(mates[2], "md5"))
}
submitted_fastqs <- bind_rows(lapply(runs, original_pair))
stopifnot(nrow(submitted_fastqs) == 24L, !anyDuplicated(submitted_fastqs$accession),
          all(ena$library_strategy == "RNA-Seq"), nrow(ena) == 24L,
          setequal(submitted_fastqs$accession, ena$run_accession))
write_sheet(submitted_fastqs, "public_original_fastqs.tsv")

# 10a.2  Distinguish preparation and retrieval from biological age
# A "p12" label keeps compatibility with files. The deposited age comes next.
lab_key <- read.table(file.path(rna_lab, "fastqs/sra_ids_bap1math1_rnaseq.txt"),
                      col.names = c("accession", "local_sample"))
stopifnot(nrow(lab_key) == 14L,
          all(grepl("RNAseq_(late|early)_(control|mutant)", ena$experiment_title)))
routes <- c("public_original_fastq", "public_sra_archive", "local_sra_fastq")
libraries <- ena %>%
  transmute(accession = run_accession, biosample = sample_accession,
            stage = ifelse(grepl("RNAseq_late_", experiment_title), "adult", "p12"),
            group = ifelse(grepl("mutant", experiment_title), "mut", "ctrl"),
            fastq_ftp, fastq_bytes, fastq_md5, read_count, base_count) %>%
  left_join(lab_key, by = "accession", relationship = "one-to-one") %>%
  left_join(submitted_fastqs, by = c("accession", "read_count"), relationship = "one-to-one") %>%
  mutate(route = case_when(stage == "adult" ~ routes[3],
                           url1 != "" & url2 != "" ~ routes[1],
                           TRUE ~ routes[2])) %>%
  relocate(local_sample, .after = group) %>%
  relocate(route, .after = base_count) %>%
  arrange(match(route, routes), accession)
issues <- filter(libraries, is.na(file1) | is.na(local_sample) != (stage == "p12"))
if (nrow(issues)) { print(issues[1, ]); stop("Check ENA pairs and accession key") }
print(with(libraries, table(stage, group, route)))
stopifnot(all(table(libraries$stage, libraries$group)["adult", ] == 7L),
          all(table(libraries$stage, libraries$group)["p12", ] == 5L))
write_sheet(libraries, "public_rnaseq_samples.tsv")

# 10a.3  Retrieve metadata by BioSample accession, independently of file order
biosamples <- read_xml(file.path(deposits, "public_rnaseq_biosamples.xml"))
sample_nodes <- xml_find_all(biosamples, "./BioSample")
stopifnot(length(sample_nodes) == 24L, all(xml_attr(sample_nodes, "access") == "public"))
sample_attributes <- function(node) {
  fields <- xml_find_all(node, "./Attributes/Attribute")
  attributes <- setNames(xml_text(fields), xml_attr(fields, "attribute_name"))
  sample_name <- xml_text(xml_find_all(node, "./Ids/Id[@db_label='Sample name']"))
  stopifnot(length(sample_name) == 1L)
  data.frame(biosample = xml_attr(node, "accession"), public_name = sample_name,
             age_days = as.integer(sub("^P", "", attributes[["age"]])),
             sex = attributes[["sex"]], tissue = attributes[["tissue"]],
             birth_date = attributes[["birth_date"]], collection_date = attributes[["collection_date"]],
             strain = attributes[["strain"]], number_public_metadata = attributes[["number"]])
}
sample_sheet <- bind_rows(lapply(sample_nodes, sample_attributes))
biology <- libraries %>%
  select(accession, biosample, stage, condition = group) %>%
  left_join(sample_sheet, by = "biosample", relationship = "one-to-one") %>%
  relocate(public_name, .after = biosample)
expected <- with(biology, paste0("RNAseq", ifelse(stage == "adult", "Late", "Early"),
                                ifelse(condition == "ctrl", "Ctrl", "Mut")))
identity_issues <- biology[is.na(biology$public_name) | !startsWith(biology$public_name, expected) |
                           (!is.na(libraries$local_sample) & biology$public_name != libraries$local_sample), ]
if (nrow(identity_issues)) { print(head(identity_issues)); stop("Resolve sample names first") }
# The final retrieval queue groups the eight original-file downloads first.
# The analysis used within-stage accession order. Restore that order
# explicitly and always join the two tables by accession.
biology <- arrange(biology, match(stage, c("p12", "adult")), accession)
print(with(biology, table(age_days, sex, condition)))
write_sheet(biology, "public_rnaseq_biology.tsv")

# 10a.4  Recover the gene under each transcript in the RNA index
# GENCODE vM10 uses inclusive 1-based starts. On a 0-based, half-open grid
# subtract one only at the start. Preserve gene ID versions for the quantifier.
# A symbol can refer to more than one gene. Never use it as the primary key.
gtf_path <- file.path(rna_lab, "gencode.vM10.annotation.gtf")
cat("Reading gene and transcript rows from", gtf_path, "\n")
# Read the 802 MB annotation in chunks. Retain only gene and transcript
# records here. Exons are read separately for the splice analysis.
gtf <- file(gtf_path, "rt")
records <- list()
repeat {
  lines <- readLines(gtf, n = 50000L)
  if (!length(lines)) break
  keep <- grepl("^[^#\\t][^\\t]*\\t[^\\t]+\\t(gene|transcript)\\t", lines, perl = TRUE)
  if (any(keep)) records[[length(records) + 1L]] <- lines[keep]
}
close(gtf)
gene_models <- data.table::fread(
  text = paste(unlist(records, use.names = FALSE), collapse = "\n"),
  header = FALSE, sep = "\t", quote = "", data.table = FALSE, nThread = 1,
  col.names = c("chrom","source","feature","start","end","score","strand","phase","attributes"))
attribute_value <- function(x, key) {
  pattern <- paste0(".*\\b", key, ' "([^"]+)".*')
  txt <- sub(pattern, "\\1", x, perl = TRUE)
  if (any(txt == x)) stop("Missing attribute ", key, " for ", x[which(txt == x)[1]])
  txt
}
gene_models$gene_id <- attribute_value(gene_models$attributes, "gene_id")
gene_models$gene_symbol <- attribute_value(gene_models$attributes, "gene_name")
genes <- gene_models %>% filter(feature == "gene") %>%
  transmute(gene_id, gene_id_unversioned = sub("\\.[^.]+$", "", gene_id), gene_symbol,
            chrom, start = start - 1L, end, strand, biotype = attribute_value(attributes, "gene_type"))
transcripts <- gene_models %>% filter(feature == "transcript") %>%
  transmute(transcript_id = attribute_value(attributes, "transcript_id"), gene_id, gene_symbol)
orphan_transcripts <- anti_join(transcripts, genes, by = c("gene_id", "gene_symbol"))
if (nrow(orphan_transcripts)) {print(head(orphan_transcripts)); stop("Missing transcript parents")}
stopifnot(!anyDuplicated(genes$gene_id), !anyDuplicated(transcripts$transcript_id))
print(filter(genes, gene_symbol %in% c("Bap1", "Dnmt3a", "Brd4")))
write_sheet(genes, "gencode_vM10_genes_bed_coordinates.tsv")
write_sheet(transcripts, "gencode_vM10_transcript_gene.tsv")
