# 66_noncg/section_66g2_panel_features.R
# What alternative predictors of GST binding are measurable in each window?
# Unit  an autosomal gene, peak or 10 kb tile with assay-specific fields
# Inputs  66g1 regional signals, 66e2 pilot measurements, 03a PC1,
#         the regenerated 66q3 GST peak annotations and 01/02 metadata
# Outputs  66_noncg/features/{chr}.parquet and prior_section56.tsv
# Working directory  research/R. Rscript 66_noncg/section_66g2_panel_features.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("66_noncg/assay_features.R")
source("shared/decimal_input.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
dir.create(feature_directory, recursive = TRUE, showWarnings = FALSE)
catalog <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv", colClasses = c(batch = "character"))
samples <- fread("01_measurements/tables/evoc_samples.tsv")
regions <- fread(file.path(out,"pilot_regions.tsv.gz"), na.strings = "NA")
pc <- fread("03_regions/tables/adult_pc1.tsv.gz")
# The nine columns used here are unchanged by the DMR direction repair.
# Keep the earlier table as an optional input for an isolated handoff test.
legacy <- Sys.getenv("NONCG_SECTION56", file.path(out,"legacy56/annotated.tsv.gz"))
autosomes <- paste0("chr", 1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste(autosomes,collapse = ",")), ",", fixed = TRUE)[[1]]
stopifnot(all(targets %in% autosomes), !anyDuplicated(pc, by = c("chrom","start")))
h5 <- reticulate::import("h5py", convert = FALSE)

# 66g2.1  First identify all previous GST observations, including chrX -----
# The earlier result asks about gains with a nonpositive CG change. Keep
# that annotation under its original names and attach it by exact span.
prior_fields <- c("Chr","Start","End","Fold","FDR","cg_mc_log2fc","mecp2_class","cg_class","residual")
prior <- fread(legacy, select = prior_fields, na.strings = "NA")
setnames(prior, c("Chr","Start","End","Fold","FDR"), c("chr","start","end","prior_Fold","prior_FDR"))
prior[, start := start - 1L]
stopifnot(!anyDuplicated(prior, by = c("chr","start","end")))
ok <- is.finite(prior$prior_Fold) & is.finite(prior$cg_mc_log2fc)
record <- data.table(used = legacy, sha256 = digest::digest(file = legacy, algo = "sha256"),
        total = nrow(prior), measured = sum(ok), up_with_nonpositive = prior[mecp2_class == "MeCP2 Up" & cg_mc_log2fc <= 0, .N],
        R2 = cor(prior$prior_Fold[ok], prior$cg_mc_log2fc[ok])^2)
print(record)
if ("chr1" %in% targets) write_precise(record, file.path(out, "prior_section56.tsv"))

# 66g2.2  Join by region ID within chromosome, then test exact overlaps
# Negative IDs identify nonoverlapping tiles. The primary frame omits
# early K119ub peaks as responses but retains them as an overlap feature.
assemble <- function(ch) {
    all <- readRDS(file.path("66_noncg/panel",paste0(ch,".rds")))
    setnames(all, "chrom", "chr")
    annotation <- regions[chr == ch]
    stopifnot(identical(as.integer(all$row[all$row >= 0]), annotation$row))
    f <- h5$File(region_file(ch), "r")
    on.exit(f$close())
    stopifnot(all(read_region_matrix(f,"row") == annotation$row),
              all(head(read_region_matrix(f,"tiles"),-1L) == all$start[all$row < 0L]))
    use <- all$row < 0L | all$row %in% annotation[feature != "K119ub_P12", row]
    q <- all[use]
    n <- core_and_tiles(f, "n", use)
    m <- core_and_tiles(f, "m", use)
    headers <- c("chr","start","end","row","center0","nref","ncg","n_gc_base","n_N",
                 "core_cre","core_artifact",grep("^nref_",names(q),value = TRUE))
    fields <- c("row","feature","group","Fold","FDR","Conc_ctrl","Conc_mut","gene_id","gene_name",
                "n_same","cre","black","black_100k","cre_100k")
    d <- merge(q[, ..headers], annotation[, ..fields], by = "row", all.x = TRUE, sort = FALSE)
    d[row < 0, `:=`(feature = "tile", group = "tile")]
    d <- merge(d, prior[chr == ch], by = c("chr","start","end"), all.x = TRUE, sort = FALSE)
    stopifnot(identical(d$row, q$row), !anyNA(d$feature), !anyDuplicated(d$row))
    discrepancies <- d[feature == "GST401" & (is.na(prior_Fold) | is.na(prior_FDR) |
                        abs(prior_Fold - Fold) > 1e-9 | abs(prior_FDR - FDR) > 1e-9)]
    if (nrow(discrepancies)) { print(discrepancies[1]); stop("Unresolved GST coordinate") }
    # Preserve integer coordinates before float32 storage. A single-
    # precision midpoint above 2^24 can move by several bases.
    coord <- c("start","end","center0")
    d[, (coord) := lapply(.SD, as.integer), .SDcols = coord]
    d[, width := end - start]
    d[, `:=`(GCpct = 100 * n_gc_base / width, cg_coverage = ncg / nref,
             block5M = paste(chr, center0 %/% 5000000, sep = "_"),
             fold5 = (match(ch,autosomes) - 1L) %% 5L,
             signal_ok = !core_cre & !core_artifact & n_N == 0L)]
    position <- match(d$center0 %/% 25000L * 25000L, pc[chrom == ch, start])
    reference <- pc[chrom == ch]
    d[, `:=`(pc1_ctrl = reference$wt[position], pc1_diff = reference$delta[position])]
    x <- IRanges(d$start + 1L, d$end)
    for (label in c("GST401","GSTbroad","K119ub","K27ac","ATAC","K27me3","K119ub_P12","gene")) {
        candidates <- annotation[feature == label]
        y <- IRanges(candidates$start + 1L, candidates$end)
        d[, (paste0("overlap_",label)) := countOverlaps(x,y)]
        if (label == "gene") next
        for (direction in c("up","down")) {
            field <- paste("overlap",label,direction,sep = "_")
            d[, (field) := countOverlaps(x,y[candidates$group == direction])]
        }
    }
    # 66g2.3  Compare genotype means on the same coordinates. Keep each
    # mark's paired batch definition, and both CH pooling conventions.
    marks <- mark_context(q, catalog)
    dna <- cg_context(q, samples)
    pilot <- pilot_context(q, n, m)
    value <- cbind(d,marks,dna,pilot)
    stopifnot(!anyDuplicated(names(value)))
    value
}
for (ch in targets) {
    frame <- assemble(ch)
    print(frame[, .(regions = .N, usable = sum(signal_ok)), by = feature])
    store_features(frame, feature_path(ch))
    cat("Saved", ch, nrow(frame), "rows and", ncol(frame), "fields in", feature_path(ch), "\n")
    rm(frame)
    invisible(gc(FALSE))
}
