# 14_perturbations/section_14b_crosswalk.R
# Do the same transcript IDs identify the same genes in M10 and M11?
# Unit    A published transcript row, then a distinct gene within a panel
# Inputs  14a published lists, 10a vM10 maps, source study vM11 annotation
# Outputs 14_perturbations/tables/published_* transcript and gene membership tables
# From research/R run   Rscript 14_perturbations/section_14b_crosswalk.R

suppressPackageStartupMessages(library(dplyr))
out <- "14_perturbations/tables"
rna <- "10_rna/tables"
m11_gtf <- "/data2/codex/work/downloads/perturbation_rna/gencode.vM11.annotation.gtf.gz"
required_overlap <- .8
without_version <- function(id) sub("\\..*$", "", id)
write_panel <- function(d, name) {
  readr::write_tsv(d, file.path(out, name), num_threads = 1, na = "")
  cat(sprintf("%s/%s   %d rows\n", out, name, nrow(d)))
}

# 14b.1  The six source lists have two selection rules
# The authors reported significant transcript tests in Table 3. Separate
# contact figures provide direction even where no numerical effect is printed.
significant <- read.delim(file.path(out,"perturbed_transcripts.tsv.gz"), quote = "")
contacts <- read.delim(file.path(out,"long_transcripts.tsv.gz"), quote = "")
table_rows <- significant %>%
  transmute(tx, name, panel_type = "supplement_table3", panel = perturbation,
            direction, effect = logFC, source_row)
figure_rows <- contacts %>%
  transmute(tx, name, panel_type = "contact_long_gene", panel = group,
            direction = ifelse(endsWith(group,"loss"),"loss","gain"), effect = logFC, source_row)
stopifnot(all(significant$FDR < .01), all(abs(figure_rows$effect) > .585, na.rm = TRUE))
published <- bind_rows(table_rows, figure_rows)
# Inspect all printed Slc4a10 rows, including the Brd4 contact without logFC.
print(filter(published, name == "Slc4a10"))

# 14b.2  Recover the historical assignment before bringing in M11 evidence
# Transcripts in the Bap1 gene index use GENCODE vM10. Removing version
# suffixes matches many IDs, but a transcript can acquire a different parent.
tx10 <- read.delim(file.path(rna, "gencode_vM10_transcript_gene.tsv")) %>%
  transmute(tx = without_version(transcript_id), gid = without_version(gene_id), gene_symbol)
stopifnot(!anyDuplicated(tx10$tx))
old_map <- published %>%
  left_join(tx10, by = "tx", relationship = "many-to-one") %>%
  mutate(same_symbol = !is.na(gene_symbol) & name == gene_symbol)
unmatched_m10 <- filter(old_map, is.na(gid))
write_panel(old_map, "published_transcript_mapping.tsv.gz")

# 14b.3  Read the annotation used for selecting the perturbation transcripts
# Match the transcript ID to its own M11 parent gene before considering a
# symbol match. Test all coordinates on the 0-based, half-open mm10 grid.
stopifnot(digest::digest(file = m11_gtf, algo = "sha256") ==
          "745a97f681f10939db87f4eeb2460b04307fd34268652fff38414c299d8c8e54")
gtf <- gzfile(m11_gtf, "rt")
records <- list()
repeat {
  chunk <- readLines(gtf, n = 50000L)
  if (!length(chunk)) break
  keep <- grepl("^[^#\\t][^\\t]*\\t[^\\t]+\\t(gene|transcript)\\t", chunk, perl = TRUE)
  if (any(keep)) records[[length(records) + 1L]] <- chunk[keep]
}
close(gtf)
annotation <- data.table::fread(text = paste(unlist(records), collapse = "\n"),
    header = FALSE, sep = "\t", quote = "", data.table = FALSE, nThread = 1,
    col.names = c("chrom","source","feature","start","end","score","strand","phase","attributes"))
field <- function(x, key) {
  value <- sub(paste0(".*\\b", key, ' "([^"]+)".*'), "\\1", x, perl = TRUE)
  if (any(value == x)) stop("Missing ", key, " for ", x[which(value == x)[1]])
  value
}
m11 <- annotation %>%
  transmute(chrom = sub("^(chr)?", "chr", chrom), start = start - 1L, end, strand,
            gid = without_version(field(attributes, "gene_id")), name = field(attributes, "gene_name"),
            feature, attributes)
# A stable ID appearing on both sex chromosomes cannot define an unambiguous
# target. Save both copies before discarding them from the lookup.
duplicated_id <- function(id) duplicated(id) | duplicated(id, fromLast = TRUE)
gene11 <- filter(m11, feature == "gene") %>% select(-attributes, -feature)
tx11 <- filter(m11, feature == "transcript") %>%
  mutate(tx = without_version(field(attributes, "transcript_id"))) %>% select(-attributes, -feature)
ambiguous_m11 <- bind_rows(filter(tx11, duplicated_id(tx)), filter(gene11, duplicated_id(gid)))
stopifnot(all(ambiguous_m11$chrom %in% c("chrX","chrY")))
write_panel(ambiguous_m11, "m11_repeated_ids.tsv")
tx11 <- filter(tx11, !duplicated_id(tx)) %>% rename_with(~paste0("m11_",.x), -tx)
gene11 <- filter(gene11, !duplicated_id(gid))

# 14b.4  Compare each paper locus with the candidate Bap1 gene
# The denominator is the first interval's width. A missing interval has no
# overlap test. A measured interval on a different chromosome has zero overlap.
fraction_inside <- function(chr, left, right, gene_chr, gene_left, gene_right) {
  overlap <- pmax(0, pmin(right, gene_right) - pmax(left, gene_left))
  ifelse(chr == gene_chr, overlap / (right - left), 0)
}
gene10 <- read.delim(file.path(rna, "gencode_vM10_genes_bed_coordinates.tsv")) %>%
  rename(gid = gene_id_unversioned, symbol = gene_symbol)
stopifnot(!anyDuplicated(gene10$gid))
loci <- contacts %>% transmute(panel = group, source_row, tx, paper_chrom = chrom,
                               paper_start = start, paper_end = end)
crosswalk <- old_map %>%
  rename(original_gid = gid, original_gene_symbol = gene_symbol) %>%
  left_join(loci, by = c("panel","source_row","tx"), relationship = "many-to-one") %>%
  left_join(tx11, by = "tx", relationship = "many-to-one") %>%
  mutate(paper_symbol_matches_M11 = !is.na(m11_name) & name == m11_name)
parent_row <- match(crosswalk$m11_gid, gene10$gid)
unique_symbols <- !duplicated_id(gene10$symbol)
symbol_row <- match(crosswalk$name, gene10$symbol)
symbol_row[!unique_symbols[symbol_row]] <- NA_integer_
candidate <- gene10[coalesce(parent_row, symbol_row), ]
m11_fraction <- with(crosswalk, fraction_inside(m11_chrom, m11_start, m11_end,
                                                 candidate$chrom, candidate$start, candidate$end))
paper_fraction <- with(crosswalk, fraction_inside(paper_chrom, paper_start, paper_end,
                                                   candidate$chrom, candidate$start, candidate$end))
# If M11 gives a locus, its overlap must pass. Fall back to paper coordinates
# only when M11 lacks that transcript. Check the paper interval too, if present.
reason <- case_when(
  !is.na(parent_row) ~ "M11_parent_gene_stable_ID",
  !is.na(symbol_row) & m11_fraction >= required_overlap ~ "unique_paper_symbol_and_M11_transcript_locus",
  !is.na(symbol_row) & is.na(crosswalk$m11_chrom) & paper_fraction >= required_overlap ~
    "unique_paper_symbol_and_paper_locus",
  TRUE ~ "unresolved")
incompatible <- (!is.na(m11_fraction) & m11_fraction < required_overlap) |
                (!is.na(paper_fraction) & paper_fraction < required_overlap)
reason[reason != "unresolved" & incompatible] <- "incongruent_locus"
accepted <- !reason %in% c("unresolved","incongruent_locus")
verified <- crosswalk %>%
  mutate(verified_gid = ifelse(accepted, candidate$gid, NA_character_),
         verified_symbol = ifelse(accepted, candidate$symbol, NA_character_),
         verified_reason = reason,
         m11_tx_in_verified_gene = ifelse(reason == "unresolved", NA_real_, m11_fraction),
         paper_interval_in_verified_gene = ifelse(reason == "unresolved", NA_real_, paper_fraction),
         strict_concordant = accepted & !is.na(original_gid) & verified_gid == original_gid &
           same_symbol & paper_symbol_matches_M11 & is.finite(m11_fraction),
         changed_parent = coalesce(original_gid, "missing") != coalesce(verified_gid, "missing"))
unresolved <- filter(verified, !accepted)
differences <- filter(verified, changed_parent | !strict_concordant)
write_panel(verified, "published_transcript_crosswalk.tsv.gz")
write_panel(differences, "published_transcript_discrepancies.tsv")
print(differences %>% filter(panel == "brd4_loss") %>%
        select(tx, name, original_gene_symbol, m11_name, verified_reason, m11_tx_in_verified_gene))

# 14b.5  Would a shorter gene at the same location qualify?
# Reverse the denominator for a separate sensitivity analysis. Restore an
# incongruent M11 parent only when paper, M11 and M10 symbols all agree.
parent <- gene10[parent_row, ]
reciprocal <- with(verified, fraction_inside(parent$chrom, parent$start, parent$end,
                                             m11_chrom, m11_start, m11_end))
restore <- with(verified, verified_reason == "incongruent_locus" & !is.na(parent_row) &
                  paper_symbol_matches_M11 & name == parent$symbol &
                  !is.na(reciprocal) & reciprocal >= required_overlap)
parent_id <- verified
parent_id$verified_gid[restore] <- parent_id$m11_gid[restore]
parent_id$verified_symbol[restore] <- parent$symbol[restore]
parent_id$verified_reason[restore] <- "M11_parent_gene_shorter_M10_locus"
parent_id$m10_gene_in_m11_transcript <- ifelse(restore, reciprocal, NA_real_)
# The archived changed_parent flag records the M11 containment audit before
# restoration. Use the actual reassigned IDs for downstream comparisons.
print(parent_id[restore, c("panel","tx","name","verified_gid","m10_gene_in_m11_transcript")])
write_panel(parent_id, "published_transcript_crosswalk_parent_id.tsv.gz")

# 14b.6  Give each gene one vote per panel
# A gene represented by opposing transcripts gets a conflict label. Its
# membership must not leak into the unlisted comparison set. For correlations
# require an observed effect and summarize multiple effects by their median.
collapse_transcripts <- function(map, gene_ids) {
  map %>%
    mutate(gid = gene_ids) %>%
    filter(!is.na(gid)) %>%
    group_by(panel_type, panel, gid) %>%
    summarise(direction = if (n_distinct(direction) == 1) first(direction) else "conflict",
              n_transcripts = n(), numeric_effect = sum(!is.na(effect)),
              published_effect = median(effect, na.rm = TRUE),
              all_symbols = paste(sort(unique(na.omit(name)), method = "radix"), collapse = ";"),
              .groups = "drop")
}
strict <- filter(verified, strict_concordant)
genes_historical <- collapse_transcripts(old_map, old_map$gid)
genes_verified <- collapse_transcripts(verified, verified$verified_gid)
genes_strict <- collapse_transcripts(strict, strict$verified_gid)
genes_parent <- collapse_transcripts(parent_id, parent_id$verified_gid)
write_panel(genes_historical, "published_gene_sets.tsv")
write_panel(genes_verified, "published_gene_sets_verified.tsv")
write_panel(genes_strict, "published_gene_sets_strict.tsv")
write_panel(genes_parent, "published_gene_sets_parent_id.tsv")
print(verified %>% group_by(panel) %>%
        summarise(rows = n(), original = sum(!is.na(original_gid)),
                  verified = sum(!is.na(verified_gid)), changed = sum(changed_parent),
                  strict = sum(strict_concordant)))
