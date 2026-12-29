# Rscript verification/contacts/check_94q3435.R
# Exact labels, counts, membership, scan decisions and historical displays.
# A 1e-11 threshold covers ratios and rank correlations. The separate
# Fisher implementation uses its default root tolerance of .Machine$double.eps^.25
# on an odds or reciprocal odds scale. Compare the three-decimal archival OR
# and compare the rerun limits using the same bound on those root scales.
source("verification/contacts/compare.R")
new <- function(sheet) fread(file.path("94_claims/tables/final", paste0(sheet, ".tsv")))
audit <- "../reviews/opus_audit"
archived <- function(path, ...) fread(file.path(audit, path), ...)
snp <- function(name, verify = FALSE, suffix = ".tsv", ...) {
  folder <- if (verify) "verify/results/" else "results/"
  archived(paste0("snp_blocks/", folder, name, suffix), ...)
}
checks <- list()
# Verify the actual fifty keys, including stage for reused Hi-C and EM names.
recorded <- archived("genotype_sweep_dna_hic_rna/genotype_dna_hic_rna.tsv")
reference <- function(name) archived(paste0("genotype_sweep_dna_hic_rna/verify/results/",name,".tsv"))
selected <- rbind(
 reference("evoc_retention_verify")[, .(assay = "evoC_CG", stage, library)],
 reference("em_recount")[, .(assay = "deep_EMseq_CH_features", stage = "adult", library = pool)],
 reference("hic_check")[, .(assay = "HiC", stage, library)],
 reference("rna_bam_depth")[, .(assay = "nuclear_RNA", stage = "adult", library)])
labels <- new("label_scope")
keys <- c("assay","stage","library")
checks$scope <- check_columns(labels, recorded, "68 measurements", keys, c("label","n_mice","call"))
checks$rechecked <- check_columns(labels[rechecked == TRUE], selected, "verifier's exact subset", keys)
calls <- archived("genotype_sweep_chromatin/genotype_chromatin.tsv")
labels <- new("chromatin_labels")
checks$chromatin <- check_columns(labels, calls[, .(library, mark, stage, label, earlier = verdict)],
                "chromatin historical screen", "library")
stopifnot(identical(labels[recorded == "MISMATCH_corroborated", library], "ATAC_mut1"),
          setequal(labels[revision == "recorded control", library], c("H2AK119ubLateCtrl3", "H2AK119ubLateMut2")),
          identical(labels[revision == "separate tissue qualification", library], "H3K27ac_260812_i18_Bap1_mut"))
pair <- snp("pairwise_concordance")[grepl("^H2AK119ubLateCtrl[34]$",lib1) & grepl("^RNAseqLateCtrl[67]$",lib2)]
for (name in c("genetic_match","metadata_compatible")) set(pair, j = name, value = as.logical(pair[[name]]))
checks$pair <- check_columns(new("July_genetic_evidence")[, disc_frac_of_nonB6 := signif(disc_frac_of_nonB6,4)],
             pair, "two July controls in each assay", c("lib1","lib2"))
markers <- archived("provenance/results/fragment_footprint.tsv")[grepl("^H2AK119ubLate|^H3K27me3Late", public_name),
      .(library = public_name, fp = fp_q30u, bg = bg_q30u, ratio = ratio_q30u)]
for (name in c("bam_markers_h2az", "bam_markers_h2az_mut")) {
 lines <- readLines(file.path(audit, "provenance/logs", paste0(name, ".log")))
 z <- fread(text = grep("^sorted_H2AZ_(ctrl|mut)_", lines, value = TRUE), header = FALSE)
 markers <- rbind(markers, z[, .(library = V1, fp = V2, bg = V3, ratio = V4)])
}
checks$footprint <- check_columns(new("July_markers")[, ratio := round(ratio,2)], markers,
     "Atoh1 footprints", "library")
marker <- archived("genotype_sweep_chromatin/verify/v_atac_markers.tsv",skip = 1L)
atac <- new("ATAC_mixture_markers")
checks$atac <- check_columns(atac[, .(library, atoh1_in, atoh1_bg, atoh1_ratio = round(atoh1_ratio,3))],
            marker, "ATAC read-one marker", "library", c("atoh1_in","atoh1_bg","atoh1_ratio"))
copies <- snp("cre_recount_normalised", TRUE)
copies[, cre_per_million := cre_unmapped * 1e6 / autosomal_mapped]
copies[, relative_cre := cre_per_million / median(cre_per_million[grepl("mut[2-6]",lib)])]
checks$cre <- check_columns(atac, copies, "Cre-word hits", "lib",
   c("cre_unmapped","autosomal_mapped","cre_per_million","relative_cre"),
   tolerance = 1e-11, exact = c("cre_unmapped","autosomal_mapped"))
mix <- snp("atac_mixture_summary", TRUE)
mix[, intermediate := intermediate_0p1_0p7 / (intermediate_0p1_0p7 + het_0p7_1p4 + hom_ge1p4)]
checks$mixture <- check_columns(atac, mix, "non-B6 mixture proxy", "lib",
  c("windows","b6","intermediate_0p1_0p7","intermediate"),
  tolerance = 1e-11, exact = c("windows","b6","intermediate_0p1_0p7"))

# Independently recover the region, its tested windows, and the BED overlap.
scan <- snp("genome_scan_tests", TRUE, ".tsv.gz")
mask <- fread("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",header = FALSE)[V1 == "chr8"]
restricted <- merge(data.table(chrom = "chr8", mb = 30:71), scan, by = c("chrom","mb"), all.x = TRUE)
restricted[, `:=`(tested = is.finite(fwer_perm), called = is.finite(fwer_perm) & fwer_perm < .05)]
restricted[, included_bp := vapply(mb, function(x)
  sum(pmax(0, pmin((x+1)*1e6, mask$V3) - pmax(x*1e6, mask$V2))), 0)]
checks$scan <- check_columns(new("linked_windows"), restricted, "linked chr8 windows", c("chrom","mb"),
        c("n_mut","n_ctrl","mut_carriers","ctrl_carriers","tested","called","included_bp"))
stopifnot(nrow(scan[fwer_perm < .05]) == sum(restricted$called),
          nrow(scan[is.finite(fwer_perm)]) == 1823L)
# Start with the archival RNA table and assign every gene by midpoint again.
genes <- fread("../investigations/rna/tables/salmon_adult_adjusted_genes.tsv")[in_model == TRUE & is.finite(padj)]
genes[, `:=`(mid = (start + end) / 2, positive = padj < .05)]
added <- genes[chrom == "chr8" & mid >= 47500000 & mid < 49000000]
checks$additions <- check_columns(new("linked_added_genes")[model == "retained"], added,
     "newly included RNA genes", "gene_id", c("gene_symbol","start","end","mid","padj","positive"),
     tolerance = 1e-11, exact = c("start","end","mid"))
spans <- list(initial_core = c(49,69), minority_core = c(47.5,69), extended_test = c(44,69), review_flag = c(30,72))
tests <- rbindlist(lapply(spans, function(interval) {
  lower <- interval[1] * 1e6
  upper <- interval[2] * 1e6
  genes[, within := chrom == "chr8" & mid >= lower & mid < upper]
  contingency <- with(genes, table(within, positive))
  fit <- fisher.test(contingency)
  data.table(start = lower, end = upper, inside = sum(genes$within), hits = contingency[2,2],
      outside = sum(!genes$within), other_hits = contingency[1,2], odds = unname(fit$estimate),
      lo = fit$conf.int[1], hi = fit$conf.int[2], p = fit$p.value)
}), idcol = "rule")
tests[, holm_four := p.adjust(p, "holm")]
results <- new("linked_RNA_definitions")[model == "retained" & assignment == "midpoint"]
checks$interval <- check_columns(results, tests, "RNA midpoint tests", "rule",
   c("start","end","inside","hits","outside","other_hits","p","holm_four"),
   tolerance = 1e-11, exact = c("start","end","inside","hits","outside","other_hits"))
for (tab in list(tests,results)) {
  for (field in c("odds","lo","hi")) {
    y <- tab[[field]]
    set(tab, j = field, value = ifelse(y > 1, 1/y, y))
  }
}
checks$odds <- check_columns(results, tests, "conditional Fisher roots", "rule",
                c("odds","lo","hi"), tolerance = .Machine$double.eps^.25)
ref <- snp("rna_de_recount",TRUE)[rule == "midpoint" & interval == "chr8:49-69"]
checks$original <- check_columns(new("linked_RNA_definitions")[model == "retained" & assignment == "midpoint" & rule == "initial_core",
  .(sig_in = hits, tested_in = inside, sig_out = other_hits, tested_out = outside, OR = round(odds,3), p = round(p,4))],
  ref, "archived core RNA test", fields = c("sig_in","tested_in","sig_out","tested_out","OR","p"))
peaks <- snp("ub_diffbind_peaks_in_interval")[interval == "core"]
checks$peaks <- check_columns(new("linked_peak_support")[rule == "initial_core"],
  peaks[, .(hits = n_inside[peaks == "up"], inside = sum(n_inside),
            other_hits = n_outside[peaks == "up"], outside = sum(n_outside))], "tested versus gained peaks",
  fields = c("hits","inside","other_hits","outside"))
libs <- snp("ub_core_peaks", TRUE)
libs[, group := ifelse(lib == "H2AK119ubLateCtrl3", "carrier_control", genotype)]
checks$densities <- check_columns(new("linked_core_library_ranges")[coordinates == "previous"],
  libs[, .(n = .N, low = min(up_core49_69_fpm), mean_fpm = mean(up_core49_69_fpm),
           high = max(up_core49_69_fpm)), by = group],
  "core density from five-digit summaries", "group", exact = "n", tolerance = .05)
# summarize.py dose_table() drops a dosage unless there are at least
# ten shared-site reads in that library before either group mean.
w <- snp("windows", FALSE, ".tsv.gz", select = c("lib","chrom","mb","dose","shared_site_reads"))[
        grepl("^H2AK119ubLate",lib) & shared_site_reads >= 10L]
w <- w[, .(delta = mean(dose[grepl("Mut",lib)],na.rm = TRUE) - mean(dose[grepl("Ctrl",lib)],na.rm = TRUE)), by = .(chrom, mb)]
signal <- fread("../reviews/opus_redteam/results/claim3_mb_table.tsv.gz", select = c("chrom","mb","ub"))
xy <- merge(w, signal, by = c("chrom","mb"))[is.finite(ub) & is.finite(delta)]
joint <- fread("67_snp_blocks/tables/ub_map_members.tsv")[both == TRUE, .(chrom, mb, ub, delta = dose_mut_minus_ctrl)]
checks$joint <- check_columns(joint, xy, "map and dosage support", c("chrom","mb"), tolerance = 1e-11)
rho <- function(d) d[, .(windows = .N, rho = cor(rank(ub), rank(delta)))]
checks$map <- check_columns(new("linked_map"), rbind(rho(xy), rho(xy[chrom == "chr8"])),
 "genome and chromosome-specific rho", fields = c("windows","rho"), tolerance = 1e-11, exact = "windows")
family <- snp("gene_family_windows")
checks$families <- check_columns(new("family_support"),
 family[, .(windows = .N, scored = sum(libs_scored > 0), nonB6_observed = sum(frac_colony_libs_nonB6 > 0, na.rm = TRUE),
            tested = sum(is.finite(p_carrier)), nominal = sum(p_carrier < .05, na.rm = TRUE)), by = family],
 "Hox and sensory clusters", "family")
write_comparisons(checks, "94q3435.tsv")
