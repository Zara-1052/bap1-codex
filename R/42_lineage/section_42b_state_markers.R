# 42_lineage/section_42b_state_markers.R
# Which normal reference elements distinguish granule cell states?
# Unit: one robust autosomal element in the Sarropoulos atlas.
# Inputs: atlas CRE annotations, 03a genes and islands, 41e Frank sites.
# Outputs: 42_lineage/tables/anchors.rds, cre_coordinates.tsv.gz,
# distance_check.tsv.gz and distance_check_counts.tsv.
# Working directory: research/R
# Rscript 42_lineage/section_42b_state_markers.R

suppressPackageStartupMessages(library(dplyr))
source("shared/external_sites.R")
source("shared/precision.R")
source_dir <- file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"), "downloads/lineage")
mariner <- file.path(Sys.getenv("BAP1_REPOS", "/data2/codex/repos"), "mariner_hi-c")
tables <- "42_lineage/tables"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
data.table::setDTthreads(2L)
atlas <- data.table::fread(file.path(source_dir, "Mouse_Cereb_ATAC_CRE_info.txt"),
                          sep = "\t", na.strings = "NA", data.table = FALSE, check.names = FALSE)
landmarks <- external_landmarks(mariner)
coding <- data.table::fread("03_regions/tables/genes.tsv.gz", data.table = FALSE)
frank <- readRDS("41_development/tables/frank/anchors.rds")
autosomes <- paste0("chr", 1:19)

# 1. The peak ID concatenates the inclusive ArchR coordinates. Subtract
# one from Start only. Keep the matrix row from before autosome selection.
fields <- c(peak = "peak", chrom = "Chr", start = "Start", end = "End", Robust = "Robust",
            annotation = "Broad genomic class", target = "Target gene",
            global_cluster = "Global CRE cluster", ref_type = "Diff. accessible in cell type",
            ref_fdr = "Diff. accessible-padj", ref_log2FC = "Diff. accessible-Log2FC",
            gc_trajectory = "Granule cell diff. cluster", pc_trajectory = "Purkinje cell diff. cluster",
            in_trajectory = "Interneuron diff. cluster", n_dynamic = "Dynamic in N neurons",
            phastCons = "phastCons (vertebrates)", age_mya = "Minimum age")
peaks <- select(atlas, all_of(fields))
stopifnot(!anyDuplicated(peaks$peak), all(peaks$Robust),
          all(with(peaks, peak == paste(chrom, start, end, sep = "_"))))
peaks <- peaks %>% mutate(order = row_number() - 1L, start = start - 1L, center = start + 250L)
stopifnot(all(peaks$end - peaks$start == 501L), identical(is.na(peaks$ref_type), is.na(peaks$ref_fdr)))

# 2. Use released membership. The original marker caller fit all states.
# Some qualifying fold changes round to exactly 3 in the table.
markers <- filter(peaks, !is.na(ref_type))
stopifnot(all(markers$ref_fdr < .01), all(markers$ref_log2FC >= 3 - 1e-6))
cat(nrow(markers), "markers including", sum(markers$ref_log2FC == 3), "printed as 3\n")
print(head(filter(markers, ref_log2FC == 3)[c("peak","ref_type","ref_fdr","ref_log2FC")]))
sites <- filter(peaks, chrom %in% autosomes)

# 3. In the initial study the 2 kb TSS exclusion used coding genes.
# Keep that behavior for historical estimates and test all genes below.
sites <- bind_cols(sites, artifact_overlap(around_center(sites, 2000L), landmarks))
sites$tss_distance <- distance_to_tss(sites, coding)
sites$cgi <- overlaps_bed(sites, landmarks$cgi)
sites <- sites %>% mutate(distal = tss_distance > 2000 & !cgi,
                         published_distal = annotation %in% c("Intergenic","Intronic"),
                         primary = clean & distal & published_distal)
sites$external_ctcf <- overlaps_bed(sites, landmarks$ctcf)

# 4. Could the same sites drive both the age and state results? Compare
# disjoint 4,001 bp windows against the main Frank comparison. A different
# test excludes any 501 bp element overlapping any 401 bp Frank core.
main <- filter(frank, clean, distal, ac_class %in% c("Early","Late"))
sites$separate_frank <- !overlaps_bed(around_center(sites, 2000L), around_center(main, 2000L))
sites$no_frank_peak <- !overlaps_bed(sites, frank)
print(sites %>% group_by(ref_type) %>% summarise(total = n(), eligible = sum(primary),
                                         apart = sum(separate_frank), .groups = "drop"), n = Inf)
saveRDS(sites, file.path(tables, "anchors.rds"))
write_precise(sites, file.path(tables, "cre_coordinates.tsv.gz"))

# 5. Test the stricter reading of the published description. Coding and
# all-gene distances must agree or become shorter when more starts enter.
distance <- select(sites, chrom, center, ref_type, primary, tss_distance)
distance$distance_all <- distance_to_tss(sites, landmarks$all_genes)
stopifnot(all(distance$distance_all <= distance$tss_distance))
distance$strict <- distance$primary & distance$distance_all > 2000
changed <- filter(distance, primary, !strict)
print(head(changed))
support <- distance %>% filter(primary) %>% group_by(ref_type) %>%
  summarise(coding = n(), all_genes = sum(strict), .groups = "drop")
cat(sum(distance$primary), "coding,", sum(distance$strict), "all genes,", nrow(changed), "excluded\n")
write_precise(distance, file.path(tables,"distance_check.tsv.gz"))
write_precise(support, file.path(tables,"distance_check_counts.tsv"))
cat("Saved marker rows and both distance definitions in", tables, "\n")
