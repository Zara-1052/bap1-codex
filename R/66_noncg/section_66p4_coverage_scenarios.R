# 66_noncg/section_66p4_coverage_scenarios.R
# How much could extra junction coverage contribute to the pUC19 CH rate?
# Unit  one deep EM-seq library and one candidate interval
# Inputs  66a1 reported rates and coverage, control FASTA and eight pUC19 CpG tables
# Outputs  66_noncg/tables/{puc_ch_scenarios.tsv,puc_interpolated_depth.tsv.gz,puc_ch_inputs.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66p4_coverage_scenarios.R

suppressPackageStartupMessages({ library(data.table); library(Biostrings) })
source("shared/precision.R")
setDTthreads(1L)
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
fasta <- file.path(repos, "mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
folder <- file.path(repos, "new/puc19_cpg")
out <- "66_noncg/tables"
meta <- fread(file.path(out,"deep_meta.tsv"))
windows <- data.table(window = c("junction","extended","padded"),
                      start = c(237L,227L,212L), end = c(309L,314L,330L))
interval <- windows[window == "extended"]

# 66p4.1  Separate both CpG strands from non-CpG cytosines ----------------
# Position 0 is the first reference base. G identifies a cytosine on the
# opposite strand. A terminal C counts as CH in these summary records.
puc <- as.character(readDNAStringSet(fasta)[["plasmid_puc19c"]])
bases <- strsplit(puc, "", fixed = TRUE)[[1]]
cytosines <- which(bases %in% c("C","G")) - 1L
starts <- which(substring(puc, seq_along(bases), seq_along(bases) + 1L) == "CG") - 1L
cp <- sort(c(starts, starts + 1L))
ch <- setdiff(cytosines, cp)
stopifnot(length(cp) == 346L, length(ch) == 1014L)
cat(length(ch), "CH strands,", sum(ch >= 237L & ch < 309L), "in the 72-base window\n")

# 66p4.2  Interpolate coverage only, independently within each strand -----
# Estimate a second local depth curve after excluding the extended interval.
# This sensitivity assumes smooth background coverage at the junction.
paths <- list()
all_depths <- estimates <- list()
for (i in seq_len(nrow(meta))) {
    lib <- meta[i]
    path <- Sys.glob(file.path(folder, paste0("*_adult_", lib$sample_id, "_*_pUC19_CpG.tsv")))
    stopifnot(length(path) == 1L)
    paths[[i]] <- data.table(path, sha256 = digest::digest(file = path, algo = "sha256"))
    calls <- fread(path)
    calls[, position := base - 1L]
    stopifnot(all(calls$position == cp), all(calls$strand == ifelse(bases[cp + 1L] == "C","F","R")))
    calls[, protected := round(coverage * freqC / 100)]
    stopifnot(abs(sum(calls$protected) / sum(calls$coverage) - lib$puc19_cpg_rate) <= .000051)
    depths <- rbindlist(lapply(c("F","R"), function(label) {
        positions <- ch[bases[ch + 1L] == if (label == "F") "C" else "G"]
        all <- calls[strand == label]
        background <- all[position < interval$start | position >= interval$end]
        # Hold the nearest available value beyond each boundary.
        interpolate <- function(d) approx(d$position, d$coverage, positions, rule = 2L)$y
        data.table(sample_id = lib$sample_id, position = positions, strand = label,
                   depth = interpolate(all), baseline = interpolate(background))
    }))
    all_depths[[i]] <- depths
    total <- sum(depths$depth)
    # 66p4.3  Scale a hypothetical bias to the reported CH denominator ----
    # A difference of one percentage point in the unmeasured excess DNA
    # shifts the aggregate by the extra fraction in percentage points.
    for (j in seq_len(nrow(windows))) {
        w <- windows[j]
        inside <- calls$position >= w$start & calls$position < w$end
        in_ch <- depths$position >= w$start & depths$position < w$end
        measured <- sum(depths$depth[in_ch])
        expected <- sum(depths$baseline[in_ch])
        extra <- max(0, measured - expected) / lib$puc19_ch_cov
        ratio <- function(select) 100 * sum(calls$protected[select]) / sum(calls$coverage[select])
        estimates[[paste(i,j)]] <- data.table(sample_id = lib$sample_id, genotype = lib$genotype,
            window = w$window, start = w$start, end = w$end, n_CpG_strands = sum(inside), n_CH_strands = sum(in_ch),
            total_CH_cov = lib$puc19_ch_cov, CH_depth_from_nearest_CpG_interpolation = total,
            total_interpolated_over_reported = total / lib$puc19_ch_cov,
            interpolated_CH_window_cov = measured, interpolated_CH_background = expected,
            scenario_extra_fraction_of_total_CH = extra, observed_puc19_CH_pct = 100 * lib$puc19_ch_rate,
            CpG_pct_in = ratio(inside), CpG_pct_out = ratio(!inside),
            apparent_bias_if_extra_CH_1pp_higher = extra, apparent_bias_if_extra_CH_2pp_higher = 2 * extra)
    }
}
scenarios <- rbindlist(estimates)
print(scenarios[window == "extended", .(sample_id, total_interpolated_over_reported,
       scenario_extra_fraction_of_total_CH, observed_puc19_CH_pct, CpG_pct_out)])
write_precise(scenarios, file.path(out, "puc_ch_scenarios.tsv"))
write_precise(rbindlist(all_depths), file.path(out,"puc_interpolated_depth.tsv.gz"))
write_precise(rbindlist(paths), file.path(out,"puc_ch_inputs.tsv"))
cat("Saved coverage sensitivities for all three interval definitions in", out, "\n")
