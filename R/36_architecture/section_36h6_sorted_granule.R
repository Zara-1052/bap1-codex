# 36_architecture/section_36h6_sorted_granule.R
# Are normally rising windows also different in purified granule-cell measurements?
# Unit  one RefSeq mRNA per gene, then one megabase containing eligible genes
# Inputs  GSE95599 gene-body CG, GSE95583 nuclear RNA and 36h1 region pairs
# Outputs  36_architecture/tables/{sorted_granule_genes.tsv.gz,
#          sorted_granule_regions.tsv,sorted_granule_contrasts.tsv,refseq_support.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36h6_sorted_granule.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("36_architecture/megabases.R")
source("36_architecture/external_windows.R")
setDTthreads(1L)
out <- "36_architecture/tables"
archive <- file.path(Sys.getenv("WORKROOT", "/data2/codex/work"), "retained/architecture")
dna_file <- "GSE95599_Methylation_Hydroxymethylation_GC_MellenM_genes.txt.gz"
rna_file <- "GSE95583_Nuclear_RNA_GC_MellenM_genes.bed.txt.gz"
grid <- readRDS(file.path(out, "reference.rds"))
pairs <- readRDS(file.path(out, "window_matches.rds"))$matches$mid$pairs

# 36h6.1  Match all six transcript fields before selecting a gene ---------
# Neither symbol nor accession alone encodes the actual measured interval.
# Exclude blank rows explicitly. Check the identity of both source lists.
dna <- fread(file.path(archive, dna_file), blank.lines.skip = TRUE, na.strings = c("","NA"))
rna <- fread(file.path(archive, rna_file), blank.lines.skip = TRUE, na.strings = c("","NA"))
setnames(dna, trimws(names(dna)))
keys <- c("Gene name","Refseq ID","Chr","Start","End","Strand")
dna <- dna[rowSums(!is.na(dna)) > 0]
rna <- rna[rowSums(!is.na(rna)) > 0]
stopifnot(!anyDuplicated(dna, by = keys), !anyDuplicated(rna, by = keys))
joint <- merge(dna, rna, by = keys, all = TRUE, sort = FALSE)
unmatched <- joint[is.na(`5mCG/CG`) | is.na(`nuclear RNA-Seq RPKM`)]
if (nrow(unmatched)) { print(unmatched[1]); stop("Incomplete RefSeq join") }
stopifnot(nrow(joint) == nrow(dna), nrow(dna) == nrow(rna))
cat(nrow(joint), "shared transcript rows\n")

# 36h6.2  Keep the longest unambiguous mRNA per autosomal gene ------------
# Both fractions equal to zero do not establish absence of methylation.
# Break ties in length by accession before assigning the genomic midpoint.
rows <- joint[, .(gene = `Gene name`, transcript = `Refseq ID`, chrom = Chr,
          start = Start, end = End, strand = Strand, mc = `5mCG/CG`, hmc = `5hmCG/CG`, rna = `nuclear RNA-Seq RPKM`)]
rows[, autosomal := chrom %in% paste0("chr", 1:19)]
rows[, eligible := autosomal & startsWith(transcript, "NM_") & mc + hmc > 0]
rows[eligible == TRUE, chromosomes := uniqueN(chrom), by = gene]
selected <- rows[eligible == TRUE & chromosomes == 1L]
stopifnot(all(selected$mc >= 0 & selected$mc <= 1), all(selected$hmc >= 0 & selected$hmc <= 1),
          min(selected$rna) >= 0, all(selected$end >= selected$start), all(selected$start > 0))
selected[, size := end - start]
setorder(selected, -size, transcript)
longest <- selected[!duplicated(gene)]
longest[, idx := megabase_index(chrom, (start + end) %/% 2L, grid)]
genes <- longest[idx %in% grid$idx[grid$valid], .(gene, transcript, chrom, start, end, strand,
                   mc = 100 * mc, hmc = 100 * hmc, rna, size, idx, log_rna = log2(1 + rna))]
rows[, `:=`(longest = transcript %in% longest$transcript, retained = transcript %in% genes$transcript)]
print(rows[, .N, by = .(autosomal, eligible, longest, retained)])
print(head(genes))

# 36h6.3  Average genes first and compare only complete pairs --------------
# These are pooled transcript measurements from a different chemistry.
# Their chromosome interval is conditional on the observed samples.
regional <- genes[, .(n = .N, mc = mean(mc), hmc = mean(hmc), log_rna = mean(log_rna)), keyby = idx]
results <- external_contrasts(regional, pairs, c("mc","hmc","log_rna"))
print(results)
write_precise(rows, file.path(out, "refseq_support.tsv.gz"))
write_precise(genes, file.path(out, "sorted_granule_genes.tsv.gz"))
write_precise(regional, file.path(out, "sorted_granule_regions.tsv"))
write_precise(results, file.path(out, "sorted_granule_contrasts.tsv"))
cat("Saved", nrow(genes), "genes and their paired-window comparisons in", out, "\n")
