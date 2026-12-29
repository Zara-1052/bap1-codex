# 66_noncg/section_66a1_assay_controls.R
# Which DNA controls and library diagnostics accompany each non-CG measurement?
# Unit  one deep EM-seq library or one male pilot library
# Inputs  eight deep sample records, mapped read summaries and lambda controls,
#         pilot EM-seq per-cycle protected and unprotected counts
# Outputs  66_noncg/tables/{deep_meta.tsv,deep_meta_exact.rds,pilot_qc.tsv,pilot_mbias.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66a1_assay_controls.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
deep <- file.path(repos, "emseq-repo")
pilot <- file.path(repos, "mariner_hi-c/biomodal/emseq")
out <- "66_noncg/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
samples <- c("ctrl_M1","ctrl_M2","ctrl_F1","ctrl_F2","mut_M1","mut_M2","mut_F1","mut_F2")
chromosomes <- paste0("chr", 1:19)
spikes <- c("phage_lambda","plasmid_puc19c","phage_Xp12","phage_T4")
sheet_path <- file.path(deep, "samples.yaml")
quality_path <- file.path(deep, "qc/general_stats_table.tsv")
sheet <- yaml::read_yaml(sheet_path)$samples
quality <- fread(quality_path, na.strings = c(".", "NA"), integer64 = "double")
stopifnot(setequal(names(sheet), samples), !anyDuplicated(quality$Sample))

# 66a1.1  Verify sample names before using the reported sex and genotype ----
# Count both mapped and unmapped records assigned to each external control.
# Retain X and Y separately. They can reveal a discrepancy in recorded sex.
mapped_reads <- function(path) {
    d <- fread(path, header = FALSE, col.names = c("chr","bp","mapped","unmapped"), integer64 = "double")
    stopifnot(!anyDuplicated(d$chr), all(c(chromosomes,"chrX","chrY",spikes) %in% d$chr))
    result <- data.table(total_mapped = sum(as.numeric(d$mapped)), mapped_Y = d[chr == "chrY", mapped],
                         mapped_X = d[chr == "chrX", mapped])
    for (chrom in spikes) {
        fields <- paste0(chrom, c("_mapped","_unmapped"))
        result[, (fields) := d[chr == chrom, .(mapped, unmapped)]]
    }
    result
}
read_lambda <- function(path, id) {
    values <- fread(path)
    stopifnot(nrow(values) == 1L, values$sample_id == id,
              abs(values$lambda_ch_rate - values$lambda_meth_reads / values$lambda_total_cov) < 1e-12)
    values
}
source_paths <- c(sheet_path, quality_path)
metadata <- list()
for (id in samples) {
    path <- Sys.glob(file.path(deep, "qc/idxstats", paste0("260629_*_adult_", id, "_*.idxstat")))
    stopifnot(length(path) == 1L)
    name <- tools::file_path_sans_ext(basename(path))
    q <- quality[match(name, Sample)]
    insert <- quality[match(paste0(name, ".good_mapq"), Sample), `Insert Size`]
    entry <- cbind(data.table(sample_id = id, library = name), as.data.table(sheet[[id]]),
                   mapped_reads(path), data.table(adapter_pct = q[["% Adapter"]], insert_size = insert,
                   GC_content = q[["GC content"]], duplication_pct = q[["% Duplication"]],
                   suffix = as.integer(sub(".*([12])$", "\\1", id))))
    stopifnot(!anyNA(entry), startsWith(id, paste0(entry$genotype, "_", entry$sex)))

    # 66a1.2  lambda CY pools CC and CT. Subtract coverage and protected
    # counts before dividing. A difference of rates has different units.
    lambda <- file.path(deep, "results", c("", "ca"), "02_aggregate/aggregated", paste0(id, "_lambda.tsv"))
    lambda <- gsub("//", "/", lambda, fixed = TRUE)
    ch <- read_lambda(lambda[1], id)
    ca <- read_lambda(lambda[2], id)
    stopifnot(entry$lambda_ch_cov == ch$lambda_total_cov, entry$lambda_ch_meth == ch$lambda_meth_reads,
              abs(entry$lambda_ch_rate - ch$lambda_ch_rate) < 1e-12, ch$lambda_total_cov > ca$lambda_total_cov)
    entry[, `:=`(lambda_ca_rate = ca$lambda_ch_rate, lambda_ca_cov = ca$lambda_total_cov,
                  lambda_ca_meth = ca$lambda_meth_reads)]
    entry[, lambda_cy_rate := (lambda_ch_meth - lambda_ca_meth) / (lambda_ch_cov - lambda_ca_cov)]
    metadata[[id]] <- entry
    source_paths <- c(source_paths, path, lambda)
}
meta <- rbindlist(metadata, use.names = TRUE)
print(meta[, .(sample_id, genotype, sex, Y_over_X = mapped_Y / mapped_X, lambda_ch_rate,
              lambda_ca_rate, lambda_cy_rate, puc19_cpg_rate)])
stopifnot(all(table(meta$genotype, meta$sex, meta$suffix) == 1L))
saveRDS(meta, file.path(out, "deep_meta_exact.rds"))
# Preserve the 12 significant digits used by the original edgeR fits.
write_precise(meta, file.path(out, "deep_meta.tsv"), digits = 12L)

# 66a1.3  Compare full 101-cycle pilot reads with a five-cycle trim --------
# Pool counts over strands and read numbers within compartment and context.
# This is a ratio of total calls. A low-coverage site has less weight.
pilot_files <- sort(Sys.glob(file.path(pilot, "stats/idxstats/260516_*.idxstat")), method = "radix")
stopifnot(length(pilot_files) == 4L)
pilot_meta <- bias <- list()
for (path in pilot_files) {
    name <- tools::file_path_sans_ext(basename(path))
    pieces <- strsplit(name, "_", fixed = TRUE)[[1L]]
    id <- paste(pieces[length(pieces) - 3:2], collapse = "_")
    entry <- cbind(data.table(sample_id = id, library = name, genotype = sub("_.*", "", id)), mapped_reads(path))
    input <- file.path(pilot, "methylDackelExtracts/mbias", paste0(name, ".combined_mbias.tsv"))
    cycles <- fread(input)
    source_paths <- c(source_paths, path, input)
    cycles[, chrom_group := fifelse(chr %in% chromosomes, "autosomes", chr)]
    selected <- cycles[chrom_group %in% c("autosomes","phage_lambda","plasmid_puc19c")]
    stopifnot(setequal(unique(selected$context), c("CpG","CHG","CHH")))
    for (trim in c(0L,5L)) {
        q <- selected[Position > trim & Position <= 101 - trim,
           .(sample_id = id, trim_either_end = trim, meth = sum(nMethylated),
             n = sum(as.numeric(nMethylated) + nUnmethylated)), by = .(chrom_group, context)]
        q[, rate := meth / n]
        bias[[paste(id, trim)]] <- q
        if (trim == 0L) {
            names <- paste(q$chrom_group, q$context, sep = "_")
            entry[, (names) := as.list(q$rate)]
        }
    }
    pilot_meta[[id]] <- entry
}
pilot_summary <- rbindlist(pilot_meta, use.names = TRUE)
print(pilot_summary[, .(sample_id, Y_over_X = mapped_Y / mapped_X, autosomes_CHG, autosomes_CHH, autosomes_CpG)])
write_precise(pilot_summary, file.path(out, "pilot_qc.tsv"))
write_precise(rbindlist(bias), file.path(out, "pilot_mbias.tsv"))
fwrite(data.table(path = source_paths), file.path(out, "assay_control_inputs.tsv"), sep = "\t")
cat("Saved deep and pilot controls in", out, "\n")
