# 38_gene_contacts/section_38a_sites.R
# Which CpGs can inform a comparison within a single, unambiguous gene?
# Unit  one mm10 CpG and its 16 DNA pools, with a gene and peak membership
# Inputs  01 count arrays, 03 annotation, 07 adult corrected regions, 09 calls,
#         artifact and gap BED files listed below
# Outputs  38_gene_contacts/tables/{genes,peaks}.rds, genic/chr*.rds, mask.tsv.gz,
#          libraries.tsv, site_coverage.tsv and Kirrel3_example.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38a_sites.R

source("38_gene_contacts/sites.R")
out <- gene_table_dir
dir.create(file.path(out, "genic"), recursive = TRUE, showWarnings = FALSE)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
mariner <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
mask_paths <- c(cre = file.path(mariner, "tads/cre_artifact_blacklist.bed"),
                artifact = file.path(mariner, "abc/reference/mm10_merged_blacklist.bed"),
                gap = file.path(lab, "workdir/Func_annotation_v2/mm10_gaps.bed"))
gene_path <- "07_regional_counts/tables/adult_genes.rds"
peak_path <- "07_regional_counts/tables/adult_peaks.rds"
effects_path <- "09_endpoint_effects/tables/adult_genes_effects.tsv.gz"
annotation_path <- "03_regions/tables/genes.tsv.gz"
atac_path <- "03_regions/tables/atac.tsv.gz"
sample_path <- "01_measurements/tables/evoc_samples.tsv"
example_gene <- "Kirrel3"

# 38a.1  Fix the order of the pools before interpreting any index -----------
# The first eight are P12. Adult changes use same-sex, same-batch differences
# between pools four columns apart. A suffix such as H8 starts counting at 0.
libraries <- fread(sample_path, select = c("sample_id", "stage", "batch", "sex", "condition"))
libraries[, offset := .I - 1L]
stopifnot(identical(libraries$stage, rep(c("P12", "adult"), each = 8)),
          identical(libraries$condition, rep(rep(c("control", "mutant"), each = 4), 2)),
          identical(libraries$sex, rep(c("female", "female", "male", "male"), 4)),
          all(libraries$batch == c(rep(3L, 8L), rep(1:2, 4))))
print(libraries)
fwrite(libraries, file.path(out, "libraries.tsv"), sep = "\t")

# 38a.2  Test the entire corrected span against the expanded artifact mask ---
# Excluding the interval on chromosome 8 is additional to the original masks.
# Keep every candidate to show whether it failed for depth, overlap or both.
masked_intervals <- lapply(mask_paths, function(path) {
    fread(path, header = FALSE, select = 1:3, col.names = c("chrom", "start", "end"))
})
masked_intervals$extra <- data.table(chrom = "chr8", start = 30000000L, end = 72000000L)
mask <- rbindlist(masked_intervals, idcol = "reason")
fwrite(mask, file.path(out, "mask.tsv.gz"), sep = "\t")
regions <- function(path) {
    x <- as.data.table(readRDS(path))
    x[, c("start", "end") := .(zero_based_start, exclusive_end)]
    x[, width := end - start]
    x[, clean_v2 := !overlaps_bed(x, mask[chrom %in% autosomes])]
    stopifnot(!anyDuplicated(x$row_id))
    x
}
genes <- regions(gene_path)
peaks <- regions(peak_path)
coding <- fread(annotation_path)[gene_type == "protein_coding"]
stopifnot(!anyDuplicated(coding$gene_id))
assigned <- coding[match(genes$gene_id, gene_id)]
unassigned <- genes[is.na(assigned$gene_id)]
if (nrow(unassigned)) { print(unassigned[1]); stop("The gene is absent from vM25.") }
stopifnot(all(genes$chrom == assigned$chrom), all(genes$start == assigned$start),
          all(genes$end == assigned$end), all(genes$name == assigned$name))
genes[, c("isolated", "strand", "tss", "ensembl") :=
          .(!assigned$overlapping_gene, assigned$strand, assigned$tss, assigned$ensembl)]
genes[, keep := eligible & clean_v2 & isolated]
peaks[, keep := eligible & clean_v2]
print(genes[, .N, by = .(eligible, clean_v2, isolated, keep)])
print(peaks[, .N, by = .(eligible, clean_v2, Annotation)])
atac <- fread(atac_path)[clean == TRUE]

# 38a.3  The opposing-call subset is only a later sensitivity analysis -------
# A gene enters the primary grid independently of the direction of DNA change.
effects <- fread(effects_path)
calls <- dcast(effects, row_id ~ mark, value.var = "call")
stopifnot(setequal(calls$row_id, genes[eligible == TRUE, row_id]))
genes[calls, on = "row_id", c("call_M", "call_H", "call_T") := .(i.mc, i.hmc, i.modc)]
genes[, oppose := call_M == 1 & call_H == -1]
print(genes[name == example_gene, .(gene_id, chrom, start, end, strand, tss, keep, oppose)])
saveRDS(genes, file.path(out, "genes.rds"))
saveRDS(peaks, file.path(out, "peaks.rds"))

# 38a.4  Assign common CpGs to unique coding spans and label local marks -----
# For a sorted, disjoint gene list the last start at or before a site is the
# only candidate. Confirm that the site is also before its exclusive end.
# M, H and T are site percentages. The original genic file stores float32.
genic_calls <- function(ch, calls) {
    g <- genes[chrom == ch & keep == TRUE][order(start)]
    k <- peaks[chrom == ch & keep == TRUE]
    stopifnot(all(head(g$end, -1L) <= tail(g$start, -1L)))
    left <- findInterval(calls$pos, g$start)
    use <- which(left > 0L & calls$pos < g$end[pmax(left, 1L)])
    gene_index <- left[use]
    site <- data.table(gene = g$row_id[gene_index], pos = calls$pos[use])
    site[, dist := abs(pos - g$tss[gene_index])]
    site[, min_depth := do.call(pmin, as.data.frame(calls$depth[use, 9:16]))]
    for (label in c("Up", "Down", "Invariant")) {
        peak <- k[Annotation == paste0("K119ub_", label)]
        site[, (label) := in_intervals(pos, peak)]
    }
    site[, active := in_intervals(pos, atac[chrom == ch])]
    stopifnot(!any(site$Up & (site$Down | site$Invariant)), !anyDuplicated(site$pos),
              !is.unsorted(site$pos), all(site$pos >= g$start[gene_index]))
    for (offset in libraries$offset) {
        j <- offset + 1L
        for (mark in c("M", "H", "T")) {
            pct <- 100 * calls$counts[use, j, mark] / calls$depth[use, j]
            set(site, j = paste0(mark, offset), value = float32(pct))
        }
    }
    site
}

# 38a.5  Inspect the first body CpG in Kirrel3 with both M and H in pool 8, then all chromosomes --
# Keep the complete denominators in this example. The count contributing to
# total modified CG can exceed the sum of the two typed counts.
example <- genes[name == example_gene & keep == TRUE]
stopifnot(nrow(example) == 1L)
# On a fresh run count all chromosomes. Set the first chromosome only
# when comparison of the earlier saved chapters has confirmed every CpG.
first_chr <- as.integer(Sys.getenv("GENIC_FIRST_CHR", "1"))
stopifnot(first_chr %in% 1:19)
site_coverage <- list()
for (ch in autosomes[first_chr:19]) {
    cg <- common_calls(ch)
    stopifnot(identical(colnames(cg$depth), libraries$sample_id))
    site <- genic_calls(ch, cg)
    if (ch == example$chrom) {
        one <- site[gene == example$row_id & dist > 2000L & M8 > 0 & H8 > 0][1]
        i <- match(one$pos, cg$pos)
        worked <- cbind(libraries, chrom = ch, pos = one$pos, as.data.table(cg$counts[i, , ]))
        worked[, depth := T + C]
        worked[, c("m_percent", "h_percent", "total_percent") :=
                   .(100 * M / depth, 100 * H / depth, 100 * T / depth)]
        print(worked[, .(offset, pos, M, H, T, C, depth, h_percent)])
        fwrite(worked, file.path(out, "Kirrel3_example.tsv"), sep = "\t")
    }
    site_coverage[[ch]] <- data.table(chrom = ch, reference = length(cg$ref),
        dyads = length(cg$pos), genic = nrow(site), in_gain = sum(site$Up),
        outside_TSS = sum(site$dist > 2000L), adult_depth5 = sum(site$min_depth >= 5L))
    print(site_coverage[[ch]])
    saveRDS(site, file.path(out, "genic", paste0(ch, ".rds")))
    fwrite(site_coverage[[ch]], file.path(out, "genic", paste0(ch, ".tsv")), sep = "\t")
    rm(cg, site)
}
site_coverage <- lapply(autosomes, function(ch) fread(file.path(out, "genic", paste0(ch, ".tsv"))))
fwrite(rbindlist(site_coverage), file.path(out, "site_coverage.tsv"), sep = "\t")
cat("Saved per-CpG memberships and percentages in", file.path(out, "genic"), "\n")
