# Rscript verification/contacts/check_31ab.R
# Check full and summit coordinate keys, calls, tested populations and mask
# counts exactly. The only floating inputs are text/Excel fields (1e-13 for
# decimal decoding differences). Every workbook is read as physical rows.
source("31_panels/panel_intervals.R")
source("shared/formats.R")
source("verification/contacts/compare.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
prior <- "../paper/evidence"
frozen <- "../reviews/synthesis_contacts/data/lab"
folder <- "31_panels/tables"
books <- readRDS(file.path(folder, "paper_peaks.rds"))
regions <- readRDS(file.path(folder, "panel_regions.rds"))
all_peaks <- as.data.table(read_parquet("../paper/fullpeaks/inputs.parquet"))
key <- c("Peak_Chr", "Peak_Start", "Peak_End")
checks <- list()
ref <- fread(file.path(prior, "workbooks.tsv"))
checks[["sources"]] <- check_columns(fread(file.path(folder, "workbooks.tsv")), ref, "adult release sizes",
    "assay", setdiff(names(ref), "dimension"), tolerance = 1e-13)
checks[["summit"]] <- check_columns(fread(file.path(folder, "summit_widths.tsv")),
    fread(file.path(prior, "summit_widths.tsv")), "adult annotation widths", "assay")
m <- fread(file.path(folder, "membership_differences.tsv"), na.strings = "NA")
ref <- fread(file.path(prior, "membership_differences.tsv"))
checks[["missing"]] <- check_columns(m, ref, "unmatched tests", c("assay", key),
    c("sign_lab", "Summit_Chr", "Summit_Start", "Summit_End", "FDR_lab", "Fold_lab"), tolerance = 1e-13)

marks <- c(K119ub = "H2AK119ub", K27ac = "H3K27ac", K27me3 = "H3K27me3", ATAC = "ATAC")
for (tp in names(books)) for (mk in names(books[[tp]])) {
    label <- paste(tp, mk)
    d <- books[[tp]][[mk]]
    if (tp == "adult") {
        x <- as.data.table(read_parquet(file.path(prior, paste0(mk, ".parquet"))))
        checks[[paste(label, "book")]] <- check_columns(d, x, paste(label, "workbook"),
            keys = key, tolerance = 1e-13, exact = c("sign", "start", "end", "width"))
    }
    x <- fread(file.path(frozen, paste0(tp, "_", mk, "_fields.tsv.gz")))
    z <- d[, .(seqnames, start, end, Peak_Start, Peak_End, label = sign)]
    checks[[paste(label, "fields")]] <- check_columns(z, x, paste(label, "frozen fields"),
        c("seqnames", "Peak_Start", "Peak_End"))
    sites <- peak_regions(d, "full")
    sites[, label := as.integer(up) - as.integer(down)]
    checks[[paste(label, "positions")]] <- check_columns(sites, all_peaks[stage == tp & assay == mk],
        paste(label, "full peaks"), bed_key, "label")
    for (sign in c("up", "down", "invariant")) {
        take <- if (sign == "invariant") d$sign == 0L else sites[[sign]]
        source <- d[take, .(chrom = Peak_Chr, start = Peak_Start, end = Peak_End, summit_start = start, summit_end = end)]
        if (sign != "invariant") {
            base <- file.path(lab, "hic/cool/paper/reference/peaks/consensus", paste0(tp, "_DPA/fullpeak_summits"))
            path <- file.path(base, paste0(tp, "_", marks[[mk]], "_fullpeak_", sign, ".bed"))
            b <- read_autosomes(path)
            if (tp == "P12") {
                s <- read_autosomes(sub("_fullpeak_", "_summit_", path))
                stopifnot(all(b$chrom == s$chrom))
                b[, `:=`(summit_start = s$start, summit_end = s$end)]
            }
            checks[[paste(label, sign, "lab")]] <- check_columns(source, b, paste(label, sign, "paired lab BEDs"), bed_key)
        }
        if (mk %in% c("K27ac", "K27me3") || (mk == "K119ub" && tp == "adult")) {
            folder_bed <- if (mk == "K119ub") "PI/adult" else "fullpeak"
            prefix <- if (tp == "P12") "P12_H3" else ""
            path <- file.path(repos, "early-modality/data", folder_bed, paste0(prefix, mk, "_fullpeak_", sign, ".bed"))
            checks[[paste(label, sign, "local")]] <- check_columns(source, read_autosomes(path),
                paste(label, sign, "early-modality"), bed_key)
        }
    }
}
sizes <- fread(file.path(folder, "masking.tsv"))
checks[["maskP13"]] <- check_columns(sizes[grepl("P13", target)], fread("../reviews/paper_supplement/mask.tsv"),
    "P13 bin mask", "target")
adult <- sizes[!grepl("P13", target), .(target, total, before_merge = clean_bins,
                                        after_merge = clean_after_merge, additional_loss = extra_loss)]
checks[["maskAdult"]] <- check_columns(adult, fread("../reviews/audit_contacts/domain_checks/mask.tsv"),
    "adult bin mask", "target")
for (tp in c("adult", "P13")) {
    run <- if (tp == "adult") "261206_TAD_chr1chr2_fix" else "261105_P13_HM_in_cmpt"
    base <- file.path(lab, "workdir/overlap/runs", run, "beds")
    for (target in names(regions$targets[[tp]]$by_bin)) {
        d <- regions$targets[[tp]]$by_bin[[target]]
        raw <- read_autosomes(file.path(base, paste0(target, ".bed")))
        checks[[paste(tp, target)]] <- check_columns(regions$targets[[tp]]$old[[target]],
            unmasked(raw, regions$mask), paste(tp, target, "old domains"), bed_key)
        x <- read_autosomes(file.path(frozen, paste0("target_", target, ".bed.gz")))
        checks[[paste("revised", target)]] <- check_columns(merge_bed(d), x, paste(tp, target, "revised domains"), bed_key)
    }
    if (tp == "adult") for (kind in c("up", "down", "all")) {
        a <- regions$tads
        if (kind != "all") a <- a[a[[kind]]]
        checks[[paste("TAD", kind)]] <- check_columns(a, read_autosomes(file.path(base, paste0("TAD_", kind, ".bed"))),
                                                       paste("TAD", kind), bed_key)
    }
}
write_comparisons(checks, "31ab_sources_and_masks.tsv")
