# 12_splicing/section_12a_alignment.R
# Did the original adult alignments use the expected animals and read totals?
# Unit    One library through fastp, STAR and the retained BAM
# Inputs  10a sample key, lab fastp JSON and STAR logs, vM10 GTF
# Outputs 12_splicing/tables/adult_original_alignment_qc.tsv and target_features.tsv.gz
# From research/R in cleave run   Rscript 12_splicing/section_12a_alignment.R

suppressPackageStartupMessages(library(dplyr))
rna <- "10_rna/tables"
lab <- "/data2/rs_256/rnaseq/mouse"
out <- "12_splicing/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
targets <- c("Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Bap1","Mecp2","Slc23a1",
             "Slc23a2","Slc2a1","Slc2a3","Gclm","Egr1","Cxxc4","Eomes","Hcrtr2")

# 12a.1  Compare submitted pairs with trimming and alignment totals
# fastp records individual reads here. STAR reports pairs. Read the exact
# historical STAR settings as data. They point to shared lab destinations
# and must never be executed in place.
metadata <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
runs <- read.delim(file.path(rna,"public_rnaseq_samples.tsv"))
adult <- metadata %>% filter(stage == "adult") %>%
  left_join(select(runs,accession,read_count),by = "accession",relationship = "one-to-one")
alignment_counts <- function(row) {
  id <- row$public_name
  metrics <- jsonlite::read_json(file.path(lab,"fastqs/trimmed",paste0(id,".json")))$summary
  before <- metrics$before_filtering
  after <- metrics$after_filtering
  logs <- file.path(lab,"aligned",paste0(id,"_Log"))
  lines <- readLines(paste0(logs,".final.out"))
  lines <- lines[grepl("|",lines,fixed = TRUE)]
  key <- trimws(sub("[|].*", "", lines))
  value <- setNames(suppressWarnings(as.numeric(sub("%$", "", trimws(sub("^[^|]*[|]","",lines))))),key)
  command <- readLines(paste0(logs,".out"))
  i <- match("##### Final effective command line:",command)
  stopifnot(!is.na(i), before$total_reads %% 2 == 0, after$total_reads %% 2 == 0)
  data.frame(row[c("public_name","accession","condition","age_days","sex")],
             SRA_raw_pairs = row$read_count, fastp_raw_pairs = before$total_reads / 2,
             fastp_trimmed_pairs = after$total_reads / 2,
             fastp_q30_raw = before$q30_rate, fastp_q30_trimmed = after$q30_rate,
             fastp_gc_raw = before$gc_content, STAR_input_pairs = value[["Number of input reads"]],
             STAR_unique_pairs = value[["Uniquely mapped reads number"]],
             STAR_unique_pct = value[["Uniquely mapped reads %"]],
             STAR_multi_pct = value[["% of reads mapped to multiple loci"]],
             STAR_unmapped_short_pct = value[["% of reads unmapped: too short"]],
             fastp_retained_fraction = after$total_reads / 2 / row$read_count,
             STAR_final_command = trimws(command[i + 1L]))
}
alignment <- bind_rows(lapply(seq_len(nrow(adult)), function(i) alignment_counts(adult[i, ])))
mismatch <- filter(alignment, SRA_raw_pairs != fastp_raw_pairs | fastp_trimmed_pairs != STAR_input_pairs)
if (nrow(mismatch)) {print(mismatch[1, ]); stop("Pair count mismatch")}
summary <- alignment %>% group_by(condition) %>%
  summarise(across(c(fastp_retained_fraction,fastp_q30_raw,STAR_unique_pct,STAR_multi_pct,
                     STAR_unmapped_short_pct), list(low = min,mean = mean,high = max)))
print(as.data.frame(summary))
readr::write_tsv(alignment,file.path(out,"adult_original_alignment_qc.tsv"),num_threads = 1)
readr::write_tsv(summary,file.path(out,"adult_alignment_by_genotype.tsv"),num_threads = 1)

# 12a.2  Choose the 17 target genes, retaining every annotated isoform
# RNA vM10 differs from the genome-wide chromatin annotation. Convert GTF
# starts once at this boundary. A printed exon_number follows RNA direction,
# including genes on the minus strand.
models <- read.delim(file.path(rna,"gencode_vM10_genes_bed_coordinates.tsv"))
selected <- filter(models,gene_symbol %in% targets)
stopifnot(nrow(selected) == length(targets),setequal(selected$gene_symbol,targets))
gtf <- file(file.path(lab,"gencode.vM10.annotation.gtf"), "rt")
pattern <- paste0('gene_name "(',paste(targets,collapse = "|"),')"')
parts <- list()
repeat {
  chunk <- readLines(gtf,n = 50000L)
  if (!length(chunk)) break
  keep <- grepl(pattern, chunk, perl = TRUE)
  if (any(keep)) parts[[length(parts) + 1L]] <- chunk[keep]
}
close(gtf)
features <- data.table::fread(text = paste(unlist(parts),collapse = "\n"), sep = "\t",
  header = FALSE, quote = "", nThread = 1, data.table = FALSE,
  col.names = c("chrom","source","feature","start","end","score","strand","phase","attributes"))
gtf_field <- function(name) {
  value <- sub(paste0(".*\\b",name,' "([^"]+)".*'),"\\1",features$attributes,perl = TRUE)
  value[value == features$attributes] <- NA_character_
  value
}
exon_number <- sub(".*exon_number ([0-9]+);.*","\\1",features$attributes)
exon_number[exon_number == features$attributes] <- NA_character_
features <- features %>% transmute(chrom, start = start - 1L, end, strand, feature,
  gene_id = gtf_field("gene_id"), gene = gtf_field("gene_name"),
  transcript_id = gtf_field("transcript_id"), transcript_name = gtf_field("transcript_name"),
  transcript_type = gtf_field("transcript_type"), exon = as.integer(exon_number))
stopifnot(setequal(features$gene_id,selected$gene_id),all(features$start < features$end),
          !anyNA(features$exon[features$feature == "exon"]))
print(count(filter(features,feature == "transcript"), gene))
readr::write_tsv(features,file.path(out,"target_features.tsv.gz"),num_threads = 1)
cat("Saved trimming, alignment and transcript annotations to",out,"\n")
