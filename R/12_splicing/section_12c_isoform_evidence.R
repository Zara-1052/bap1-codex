# 12_splicing/section_12c_isoform_evidence.R
# Do diagnostic splice events support a change in DNMT3A or TET RNA isoforms?
# Unit    Junction or coding interval, then each adult library
# Inputs  12a M10 transcript structures, adult STAR junction tables and indexed BAMs
# Outputs 12_splicing/tables/dnmt3a_* and tet_isoform_* annotations and counts
# From research/R in cleave run   Rscript 12_splicing/section_12c_isoform_evidence.R

suppressPackageStartupMessages({library(Rsamtools); library(cigarillo); library(dplyr)})
source("12_splicing/read_blocks.R")
lab <- "/data2/rs_256/rnaseq/mouse/aligned"
out <- "12_splicing/tables"
features <- read.delim(file.path(out,"target_features.tsv.gz"))
adult <- read.delim("10_rna/tables/public_rnaseq_biology.tsv") %>%
  filter(stage == "adult") %>% select(sample = public_name, condition, age_days, sex)
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,paste0(name,".tsv")),num_threads = 1)
  cat(sprintf("%s   %d rows\n",name,nrow(x)))
}
tet1_long <- "ENSMUST00000174189.1"
tet1_alternative <- "ENSMUST00000050826.13"
tet3_long <- "ENSMUST00000186548.6"
tet3_short <- "ENSMUST00000089622.10"

# 12c.1  Separate complete coding families from partial annotations
# Require start and stop codons as well as the diagnostic coding length
# for the DNMT3A families. Keep other annotated transcripts visible when
# deciding whether a junction uniquely identifies a family.
coding <- features %>% filter(!is.na(transcript_id)) %>% group_by(transcript_id) %>%
  summarise(coding_bases = sum((end-start)[feature == "CDS"]),
            complete_start_stop = all(c("start_codon","stop_codon") %in% feature), .groups = "drop")
models <- features %>% filter(feature == "transcript") %>%
  select(transcript_id,gene,chrom,strand,transcript_name,transcript_type) %>%
  left_join(coding, by = "transcript_id", relationship = "one-to-one")
dnmt <- models %>% filter(gene == "Dnmt3a") %>%
  transmute(transcript_id,transcript_name,transcript_type,
            coding_aa_annotated = coding_bases %/% 3, complete_start_stop,
            long_full_length = coding_bases == 908 * 3 & complete_start_stop,
            short_full_length = coding_bases == 689 * 3 & complete_start_stop)
tet <- models %>% filter(gene %in% c("Tet1","Tet2","Tet3")) %>%
  mutate(coding_aa = coding_bases %/% 3) %>% select(-coding_bases) %>% relocate(coding_aa,.before = complete_start_stop)
long_ids <- dnmt$transcript_id[dnmt$long_full_length]
short_ids <- dnmt$transcript_id[dnmt$short_full_length]
stopifnot(setequal(long_ids,c("ENSMUST00000020991.14","ENSMUST00000174817.7")),
          setequal(short_ids,c("ENSMUST00000172689.7","ENSMUST00000111186.7")),
          all(tet$coding_aa[match(c(tet1_long,tet3_long,tet3_short),tet$transcript_id)] == c(2039,1803,1668)))
write_tsv(dnmt,"dnmt3a_transcript_annotation")
write_tsv(tet,"tet_isoform_annotation")

# 12c.2  Which introns distinguish DNMT3A families?
# Order genomic exons from low to high coordinate on either strand. Adjacent
# exons define a skipped reference interval from the left exon end to the
# next exon start. Family-exclusive junctions may occur in partial transcripts.
exon_pairs <- features %>% filter(feature == "exon") %>%
  arrange(transcript_id,start,end) %>% group_by(transcript_id) %>%
  transmute(gene,chrom,intron_start = end,intron_end = lead(start)) %>%
  filter(!is.na(intron_end)) %>% ungroup() %>% distinct()
dnmt_junctions <- exon_pairs %>% filter(gene == "Dnmt3a") %>%
  group_by(chrom,intron_start,intron_end) %>%
  summarise(transcript_ids = paste(sort(unique(transcript_id), method = "radix"), collapse = ","),
            strict_long = all(transcript_id %in% long_ids),
            strict_short = all(transcript_id %in% short_ids),
            in_long = any(transcript_id %in% long_ids), in_short = any(transcript_id %in% short_ids),
            .groups = "drop") %>%
  mutate(diagnostic_long = intron_start == 3873428 & intron_end == 3895542,
         diagnostic_short = intron_start == 3891860 & intron_end == 3895542,
         long_family = in_long & !in_short, short_family = in_short & !in_long,
         common = in_long & in_short) %>% select(-in_long,-in_short) %>%
  relocate(diagnostic_long,diagnostic_short,.after = transcript_ids)
diagnostic <- filter(dnmt_junctions,diagnostic_long | diagnostic_short)
print(diagnostic)
stopifnot(nrow(diagnostic) == 2L, diagnostic$long_family[diagnostic$diagnostic_long],
          diagnostic$strict_short[diagnostic$diagnostic_short])
write_tsv(dnmt_junctions,"dnmt3a_junction_annotation")

# 12c.3  Use distinct upstream features for Tet1 and Tet3
# The short Tet1 isoform is absent from M10. Treat the first coding segment
# relative to the third and later segments as a proxy only. Tet1 is minus
# strand, so its first segment has the highest genomic coordinates.
tet1_coding <- features %>% filter(transcript_id == tet1_long,feature == "CDS") %>%
  arrange(desc(start)) %>% select(chrom,start,end)
cds <- bind_rows(Tet1_long_CDS = tet1_coding[1, ],
                 Tet1_downstream_CDS = tet1_coding[-c(1L,2L), ],.id = "feature_group") %>%
  mutate(feature_type = "CDS")
transcript_junctions <- function(id) {
  exon_pairs %>% filter(transcript_id == id) %>% select(chrom,start = intron_start,end = intron_end)
}
tet1 <- transcript_junctions(tet1_long)
tet3_a <- transcript_junctions(tet3_long)
tet3_b <- transcript_junctions(tet3_short)
tet1_upstream <- filter(tet1,start == 62864861,end == 62878151)
tet3_a_only <- dplyr::setdiff(tet3_a,tet3_b) %>% filter(start == 83441273,end == 83454749)
tet3_b_only <- dplyr::setdiff(tet3_b,tet3_a) %>% filter(start == 83441273,end == 83441549)
stopifnot(nrow(tet1_upstream) == 1L,
          nrow(dplyr::intersect(tet1_upstream,transcript_junctions(tet1_alternative))) == 1L,
          nrow(tet3_a_only) == 1L, nrow(tet3_b_only) == 1L)
tet_junctions <- bind_rows(
  Tet1_long_junction = tet1_upstream,
  Tet1_downstream_junctions = filter(tet1,end < tet1_upstream$start),
  Tet3_long_junction = tet3_a_only, Tet3_short_junction = tet3_b_only,
  Tet3_shared_junctions = dplyr::intersect(tet3_a,tet3_b), .id = "feature_group") %>%
  mutate(feature_type = "splice_intron")
stopifnot(!anyDuplicated(tet_junctions[c("chrom","start","end")]))
write_tsv(bind_rows(cds,tet_junctions),"tet_isoform_features")

# 12c.4  Count diagnostic fragments and compare with retained STAR reads
# STAR counts at separate junctions can include the same query twice.
# Form a union of query names over the diagnostic set within each library.
interval_key <- function(start,end) paste(start,end,sep = ":")
dnmt_junctions$key <- with(dnmt_junctions,interval_key(intron_start,intron_end))
dnmt_counts <- tet_counts <- list()
for (i in seq_len(nrow(adult))) {
  id <- adult$sample[i]
  bam <- file.path(lab,paste0(id,"_Aligned.sortedByCoord.out.bam"))
  star <- star_junctions(file.path(lab,paste0(id,"_SJ.out.tab")),c("chr12","chr10","chr6"))
  star$key <- with(star,interval_key(intron_start,intron_end))
  reads <- unique_primary_reads(bam, "chr12", min(dnmt_junctions$intron_start), max(dnmt_junctions$intron_end))
  events <- splice_events(reads)
  events$key <- with(events,interval_key(intron_start,intron_end))
  dnmt_fragments <- function(group) {
    ids <- events$qname[events$key %in% dnmt_junctions$key[group]]
    n_distinct(ids)
  }
  dnmt_star <- function(group) {
    sum(star$unique_reads[star$chrom == "chr12" & star$key %in% dnmt_junctions$key[group]])
  }
  dnmt_counts[[id]] <- data.frame(adult[i, ],
    long_diagnostic_STAR = dnmt_star(dnmt_junctions$diagnostic_long),
    short_diagnostic_STAR = dnmt_star(dnmt_junctions$diagnostic_short),
    long_diagnostic_BAM_fragments = dnmt_fragments(dnmt_junctions$diagnostic_long),
    short_diagnostic_BAM_fragments = dnmt_fragments(dnmt_junctions$diagnostic_short),
    strict_long_BAM_fragments = dnmt_fragments(dnmt_junctions$strict_long),
    strict_short_BAM_fragments = dnmt_fragments(dnmt_junctions$strict_short),
    shared_BAM_fragments = dnmt_fragments(dnmt_junctions$common))
  # Tet1 and Tet3 are on distinct chromosomes. Query the span of all
  # isoforms, retaining chromosomal identity in the exact splice match.
  row <- adult[i, ]
  for (target in c("Tet1","Tet3")) {
    exons <- filter(features,gene == target,feature == "exon")
    chr <- unique(exons$chrom)
    reads <- unique_primary_reads(bam,chr,min(exons$start),max(exons$end))
    events <- splice_events(reads)
    keys <- with(events,interval_key(intron_start,intron_end))
    if (target == "Tet1") {
      aligned <- aligned_bases(cds,cigar_blocks(reads))
      for (label in unique(cds$feature_group)) {
        use <- cds$feature_group == label
        row[[paste0(label,"_depth")]] <- sum(aligned[use]) / sum((cds$end - cds$start)[use])
      }
    }
    for (label in unique(tet_junctions$feature_group[tet_junctions$chrom == chr])) {
      segments <- filter(tet_junctions,feature_group == label)
      selected <- with(segments, interval_key(start,end))
      row[[paste0(label,"_BAM_fragments")]] <- n_distinct(events$qname[keys %in% selected])
      row[[paste0(label,"_STAR_junction_sum")]] <- sum(star$unique_reads[star$chrom == chr & star$key %in% selected])
    }
  }
  tet_counts[[id]] <- row
  cat(id,"diagnostic long and short Dnmt3a fragments",
      dnmt_counts[[id]]$long_diagnostic_BAM_fragments,dnmt_counts[[id]]$short_diagnostic_BAM_fragments,"\n")
}
write_tsv(bind_rows(dnmt_counts),"dnmt3a_isoform_junctions_per_sample")
write_tsv(bind_rows(tet_counts),"tet_isoform_per_library")
