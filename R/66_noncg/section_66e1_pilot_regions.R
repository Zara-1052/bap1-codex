# 66_noncg/section_66e1_pilot_regions.R
# Which genes and chromatin peaks should receive the pilot measurements?
# Unit  a GENCODE vM25 gene body or a tested interval on chr1–19
# Inputs  66a2 genes, original adult and early peak definitions and two masks
# Outputs  66_noncg/tables/pilot_regions.{rds,tsv.gz}, pilot_p12_exclusions.tsv,
#          pilot_region_inputs.tsv and pilot_feature_counts.tsv
# Working directory  research/R. Rscript 66_noncg/section_66e1_pilot_regions.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("shared/decimal_input.R")
source("shared/intervals.R")
setDTthreads(1L)
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
lab <- file.path(repos, "mariner_hi-c")
pi <- file.path(repos, "early-modality/data/PI")
peaks <- file.path(lab,"peaks")
out <- "66_noncg/tables"
autosomes <- paste0("chr", 1:19)
sizes <- readRDS(file.path(out, "pilot_header_counts.rds"))$sizes
directions <- c("up","down","invariant")
key <- c("chr","start","end")
adult_files <- file.path(pi,"adult",paste0("K119ub_fullpeak_",directions,".bed"))
p12_files <- file.path(pi,"p12",paste0("P12_H2AK119ub_",directions,".bed"))
tested <- c(K119ub = file.path(peaks,"diffbind/K119ub_diffbind_results_summit_appended_ap.txt"),
    GST401 = file.path(peaks,"mecp2/MeCP2_annotated.txt"),
    GSTbroad = file.path(repos,"emseq-repo/data/mecp2_diffbind.txt"),
    K27ac = file.path(peaks,"diffbind/K27ac_diffbind_results_summit_appended_ap.txt"),
    K27me3 = file.path(peaks,"diffbind/K27me3_diffbind_results_summit_appended_ap.txt"),
    ATAC = file.path(peaks,"diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"))
masks <- file.path(lab,"tads",c("cre_artifact_blacklist.bed","mm10-blacklist.v2.bed"))

# 66e1.1  Require a unique full-width match and the same significance class
# in the adult PI peak BEDs. This study used their left boundary as stored.
# Section 66e2 retains the omitted first base as a separate comparison.
read_bed <- function(path) fread(path, header = FALSE, sep = "\t", select = 1:3,
                                 col.names = key, na.strings = c("NA",""))
read_beds <- function(files) {
    data <- setNames(lapply(files, read_bed), directions)
    rbindlist(data, idcol = "group")
}
read_tests <- function(path) {
    header <- names(fread(path, nrows = 0))
    wanted <- c("seqnames","start","end","Peak_Chr","Peak_Start","Peak_End",
                "Summit_Start","Summit_End","width","FDR","Fold","Conc_ctrl","Conc_mut")
    d <- as.data.table(tsv_decimal(path, intersect(wanted, header)))
    if ("Peak_Chr" %in% header) {
        setnames(d, c("Peak_Chr","Peak_Start","Peak_End"), key)
        d[, summit0 := (Summit_Start - 1 + Summit_End) %/% 2]
        d[, c("Summit_Start","Summit_End") := NULL]
    } else setnames(d,"seqnames","chr")
    stopifnot(!anyDuplicated(d, by = key), all(d$end - d$start + 1 == d$width),
              !anyNA(d[, .(FDR,Fold,Conc_ctrl,Conc_mut)]))
    d[, group := fcase(FDR < .05 & Fold > 0, "up", FDR < .05 & Fold < 0, "down", default = "invariant")]
    d[, width := NULL]
    d
}
adult <- read_beds(adult_files)
ub <- read_tests(tested["K119ub"])
same_class <- c(key,"group")
unmatched <- adult[!ub, on = same_class]
if (nrow(unmatched)) { print(unmatched[1]); stop("Unmatched PI peak") }
stopifnot(!anyDuplicated(adult, by = key))
adult <- ub[adult, on = same_class]
print(adult[1:3])

# 66e1.2  Recover the earlier coordinate failure without admitting it into
# any assay denominator. Keep every excluded record with its source row.
p12 <- read_beds(p12_files)
p12[, input_row := seq_len(.N), by = group]
missing <- !complete.cases(p12[, ..key])
stopifnot(all(rowSums(is.na(p12[missing, ..key])) == length(key)))
complete <- p12[!missing]
duplicate <- duplicated(complete, by = c(key,"group"))
excluded <- rbind(p12[missing][, reason := "all coordinates missing"],
                  complete[duplicate][, reason := "repeated interval and class"])
print(excluded[, .N, by = .(group, reason)])
write_precise(excluded, file.path(out, "pilot_p12_exclusions.tsv"))
early <- complete[!duplicate, .(chr,start,end,group)]
stopifnot(!anyDuplicated(early, by = key))

# 66e1.3  Build the full panel with a stable zero-based row in release order
# The other DiffBind tests use inclusive coordinates. Convert just their
# left edges. GST401 denotes a summit window while GSTbroad uses full peaks.
gene <- readRDS(file.path(out, "deep_observations.rds"))$genes[, .(gene_name,gene_id,chr,start,end,strand)]
gene[, group := "gene"]
collection <- list(gene = gene, K119ub = adult, K119ub_P12 = early)
for (label in setdiff(names(tested), "K119ub")) {
    d <- read_tests(tested[[label]])
    d[, start := start - 1L]
    collection[[label]] <- d
}
all_regions <- rbindlist(collection, use.names = TRUE, fill = TRUE, idcol = "feature")
regions <- all_regions[chr %in% autosomes]
regions[, `:=`(width = end - start, center0 = (start + end) %/% 2L, row = .I - 1L)]
stopifnot(all(regions$width > 0L), all(regions$start >= 0L), all(regions$end <= sizes[regions$chr]))
print(regions[, .N, by = .(feature, group)])

# 66e1.4  Count overlaps within chromosome using half-open intervals -------
# Self-overlap is counted in n_gene for a gene, and removed from n_same.
# Store the two masks at the feature and over both extended flanks.
ranges <- function(d) as_bed_ranges(d[, .(chrom = chr,start,end)])
focal <- ranges(regions)
outer <- as_bed_ranges(regions[, .(chrom = chr, start = start - 100000L, end = end + 100000L)])
cre_mask <- ranges(read_bed(masks[1]))
blacklist <- ranges(read_bed(masks[2]))
regions[, `:=`(cre = countOverlaps(focal, cre_mask) > 0L, black = countOverlaps(focal, blacklist) > 0L,
               cre_100k = countOverlaps(outer, cre_mask) > 0L, black_100k = countOverlaps(outer, blacklist) > 0L,
               near_edge = start < 100000L | end > sizes[chr] - 100000L)]
regions[, n_gene := countOverlaps(focal, focal[regions$feature == "gene"])]
regions[, n_same := countOverlaps(focal[.I], focal[.I]) - 1L, by = feature]
for (label in c("K119ub","GST401","K27ac","K27me3","ATAC")) {
    levels <- if (label == "K119ub") directions else directions[1:2]
    for (direction in levels) {
        subset <- regions$feature == label & regions$group == direction
        field <- paste(if (label == "K119ub") "ub" else label, direction, sep = "_")
        regions[, (field) := countOverlaps(focal, focal[subset])]
    }
}
stats <- regions[, .(n = .N, cre = sum(cre), black = sum(black), cre_100k = sum(cre_100k),
             black_100k = sum(black_100k), near_edge = sum(near_edge), repeats = sum(n_same > 0L)), by = feature]
print(stats)
write_precise(stats,file.path(out, "pilot_feature_counts.tsv"))
saveRDS(regions, file.path(out, "pilot_regions.rds"))
write_precise(regions, file.path(out, "pilot_regions.tsv.gz"), digits = 12L)
source_paths <- c(adult_files, p12_files, tested, masks, file.path(Sys.getenv("WORK", "/data2/codex/work"),
                         "reference_data/mm10.fa.fai"))
write_precise(data.table(path = source_paths, bytes = file.size(source_paths),
         sha256 = vapply(source_paths, function(p) digest::digest(file = p, algo = "sha256"), "")),
         file.path(out, "pilot_region_inputs.tsv"))
cat("Saved", nrow(regions), "distinct panel rows in", out, "\n")
