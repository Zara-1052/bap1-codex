# 32_promoters/section_32f_candidates.R
# Which genes and regulatory candidates can be compared before thresholding by contact?
# Unit  one common ABC gene or element, then one expressed adult coding gene
# Inputs  ABC neighborhoods, vM25 transcripts and 03a genes, 11a workbooks and 32e mask
# Outputs  32_promoters/tables/{genes,elements,transcript_windows,rna_adult,rna_P13}.rds,
#          gene_flow.tsv, promoter_cohort.tsv.gz and unmatched_genes.tsv.gz
# Working directory  research/R. Rscript 32_promoters/section_32f_candidates.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("32_promoters/abc_loci.R")
setDTthreads(1L)
out <- "32_promoters/tables"
mariner <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
abc <- file.path(mariner, "abc/repo/results")
tads <- file.path(mariner, "tads")
genome <- file.path(mariner, "abc/reference/gencode.vM25.annotation.gtf.gz")
rna_sources <- c(P13 = file.path(tads, "young_timepoint_rna-seq-Bap1Math1paired_ctrl_mut_Results.xlsx"),
                 adult = file.path(tads, "adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx"))
mask <- readRDS(file.path(out, "contact_mask.rds"))
minimum_expression <- 20
resolution <- 5000L

# 32f.1  Match candidate identities across conditions before seeing RNA -----
# The consensus ATAC BED supplied both peak lists. The centered ABC
# windows differ in width from that original file. Check both sources.
consensus <- read_contact_bed(file.path(mariner, "peaks/atac_seq/consensus_all.bed"))
for (genotype in c("WT", "KO")) {
    called <- read_contact_bed(file.path(abc, paste0(genotype, "_cerebellum"), "Peaks/macs2_peaks.narrowPeak"))
    stopifnot(identical(consensus, called))
}
control <- candidate_table(abc, "WT", "Gene")
mutant <- candidate_table(abc, "KO", "Gene")
genes <- matched_candidates(control, mutant)
print(genes[name == "Kirrel3", .(chrom, start, end, tss, strand, name, ac_wt, ac_ko)])
elements <- matched_candidates(candidate_table(abc, "WT", "Enhancer"), candidate_table(abc, "KO", "Enhancer"))
print(elements[, .N, by = class])

# 32f.2  Reconcile stable identifiers and coordinates against all gene types
# ABC uses a strand boundary, start on + and end on −. The alternate
# direct-transcribed-base definition in chapter 33 uses end − 1 on −.
v25 <- fread("03_regions/tables/all_genes.tsv.gz")
loci <- v25[, .(Ensembl_ID = ensembl, symbol = name, chrom, start, end, strand)]
identity <- c("Ensembl_ID", "chrom", "start", "end", "strand")
stopifnot(!anyDuplicated(loci, by = identity), !anyDuplicated(genes, by = identity))
index <- loci[genes, on = identity, which = TRUE]
genes[, symbol := loci$symbol[index]]
duplicate <- loci$symbol[duplicated(loci$symbol) | duplicated(loci$symbol, fromLast = TRUE)]
genes[, unambiguous := !is.na(symbol) & name == symbol & !symbol %in% duplicate]
unmatched <- genes[unambiguous == FALSE, .(chrom, start, end, strand, name, Ensembl_ID, symbol)]
print(head(unmatched[chrom %in% autosomes]))
fwrite(unmatched, file.path(out, "unmatched_genes.tsv.gz"), sep = "\t", na = "NA")

# 32f.3  Keep candidates without a transcript start in their own window ----
# All transcript isoforms and both coding and noncoding genes contribute
# to the 2 kb exclusion. The main cohort uses only the Cre gene exclusion
# and the larger masked neighborhood of the promoter.
tx <- rtracklayer::import(genome, format = "gtf", feature.type = "transcript")
tss <- ifelse(as.character(strand(tx)) == "+", start(tx) - 1L, end(tx))
transcripts <- data.table(chrom = as.character(seqnames(tx)), start = tss - 2000L, end = tss + 2000L)
windows <- union_bed(transcripts[chrom %in% autosomes])
genes[, tss_clean := !overlaps_bed(genes[, .(chrom, start = tss - 7500L, end = tss + 7500L)], mask)]
genes[, gene_clean := !overlaps_bed(genes, mask)]
genes[, cre_free := !overlaps_bed(genes, read_contact_bed(file.path(tads, "cre_artifact_blacklist.bed")))]
genes[, c("length","tbin") := .(end - start, tss %/% resolution)]
elements[, mid := (start + end) %/% 2L]
elements[, ebin := mid %/% resolution]
elements[, clean := !overlaps_bed(elements, mask)]
elements[, away_tss := !overlaps_bed(elements, windows)]
print(elements[, .N, by = .(class, eligible = clean & away_tss)])

# 32f.4  Attach both original RNA sheets. The P13 contact label pairs
# the early Hi-C cohort with the young RNA release, labeled P12 in 11a.
for (age in names(rna_sources)) {
    released <- workbook_expression(rna_sources[[age]], age)
    saveRDS(released, file.path(out, paste0("rna_", age, ".rds")))
    genes <- merge(genes, released, by = "name", all.x = TRUE, sort = FALSE)
    cat(age, sum(!is.na(genes[[paste0(age, "_lfc")]])), "matched symbols\n")
}
criteria <- list("shared ABC genes" = rep(TRUE, nrow(genes)),
                 "has adult RNA" = !is.na(genes$adult_lfc),
                 "protein coding" = genes$gene_type == "protein_coding",
                 "autosomal" = genes$chrom %in% autosomes,
                 "unique symbol and GENCODE locus" = genes$unambiguous,
                 "TSS +/- 7.5 kb clean and gene avoids Cre" = genes$tss_clean & genes$cre_free,
                 "adult baseMean >= 20" = genes$adult_mean >= minimum_expression)
eligible <- Reduce("&", criteria, accumulate = TRUE)
flow <- data.table(step = names(criteria), n = vapply(eligible, sum, 0))
print(flow)
genes[, primary := eligible[[length(eligible)]]]
stopifnot(!anyNA(genes$primary))
primary <- genes[primary == TRUE]
shared_start <- duplicated(primary, by = c("chrom", "tbin")) | duplicated(primary, by = c("chrom", "tbin"), fromLast = TRUE)
cat(sum(shared_start), "genes share a primary 5 kb TSS bin\n")
keep <- c("chrom", "start", "end", "strand", "name", "Ensembl_ID", "tss", "gene_clean", "adult_mean",
          "adult_lfc", "adult_se", "adult_padj", "P13_mean", "P13_lfc", "P13_se", "P13_padj")
fwrite(flow, file.path(out, "gene_flow.tsv"), sep = "\t")
write_precise(primary[, ..keep], file.path(out, "promoter_cohort.tsv.gz"))
saveRDS(genes, file.path(out, "genes.rds"))
saveRDS(elements, file.path(out, "elements.rds"))
saveRDS(windows, file.path(out, "transcript_windows.rds"))
cat("Saved gene eligibility, candidate activities and transcript-start windows in", out, "\n")
