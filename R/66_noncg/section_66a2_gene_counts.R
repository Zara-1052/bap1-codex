# 66_noncg/section_66a2_gene_counts.R
# Which gene bodies have enough CA and CC+CT observations in every library?
# Unit  one GENCODE vM25 protein-coding gene by assay and deep EM-seq library
# Inputs  66a1 sample metadata, full BED, CH and CA laboratory aggregate tables
# Outputs  66_noncg/tables/{deep_counts.tsv.gz,deep_observations.rds,coverage.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66a2_gene_counts.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("shared/intervals.R")
setDTthreads(1L)
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
deep <- file.path(repos, "emseq-repo")
bed <- file.path(deep, "data/gene_bodies.protein_coding.bed")
cre_path <- file.path(repos, "mariner_hi-c/tads/cre_artifact_blacklist.bed")
directories <- c(CH = file.path(deep, "results/02_aggregate/aggregated"),
                 CA = file.path(deep, "results/ca/02_aggregate/aggregated"))
out <- "66_noncg/tables"
meta <- readRDS(file.path(out, "deep_meta_exact.rds"))
ids <- meta$sample_id
min_sites <- 100L
min_calls <- 2500L
keys <- c("gene_name","gene_id","chr","start","end","strand","gene_type","gene_length")
fields <- c("n_ch_sites","total_coverage","meth_reads")

# 66a2.1  Gene symbols can repeat. Every input must have the same ID order
# and full coordinates. The lab BED already uses zero-based half-open loci.
genes <- fread(bed, header = FALSE, col.names = c("chr","start","end","gene_name","gene_id",
                                                 "strand","gene_type","gene_length"))
setcolorder(genes, keys)
genes[, ensembl := sub("[.].*$", "", gene_id)]
stopifnot(!anyDuplicated(genes$gene_id), !anyDuplicated(genes$ensembl),
          all(genes$gene_length == genes$end - genes$start), all(genes$gene_type == "protein_coding"))
artifact <- fread(cre_path, header = FALSE, col.names = c("chrom","start","end","label"))
intervals <- genes[, .(chrom = chr, start, end)]
genes[, cre := overlaps_bed(intervals, artifact)]
genes[, autosome := chr %in% paste0("chr", 1:19)]
genes[, duplicate_name := duplicated(gene_name) | duplicated(gene_name, fromLast = TRUE)]
print(genes[, .N, by = .(autosome, cre, duplicate_name)])

# 66a2.2  Load counts and lambda under the same definition of context ------
# The laboratory supplied gene-level counts. For the original model keep
# the exact aggregate lambda value separately from the QC sheet.
read_assay <- function(directory) {
    files <- file.path(directory, paste0(ids, "_genebody_mch.tsv"))
    matrices <- setNames(lapply(fields, function(field)
        matrix(NA_real_, nrow(genes), length(ids), dimnames = list(genes$gene_id, ids))), fields)
    conversion <- numeric(length(ids))
    for (i in seq_along(ids)) {
        d <- fread(files[i])
        stopifnot(nrow(d) == nrow(genes))
        for (key in keys) {
            wrong <- which(d[[key]] != genes[[key]] | is.na(d[[key]]))
            if (length(wrong)) { print(d[wrong[1]]); stop("Unexpected ", key, " in ", files[i]) }
        }
        for (field in fields) matrices[[field]][, i] <- d[[field]]
        control <- fread(file.path(directory, paste0(ids[i], "_lambda.tsv")))
        stopifnot(control$sample_id == ids[i])
        conversion[i] <- control$lambda_ch_rate
    }
    list(counts = matrices, lambda = conversion, files = files)
}
ch <- read_assay(directories["CH"])
ca <- read_assay(directories["CA"])
# CY combines CC and CT. Subtract integer numerators and denominators
# separately, then form the ratio. It can contain biological signal.
cy <- Map("-", ch$counts, ca$counts)
counts <- list(CH = ch$counts, CA = ca$counts, CY = cy)
print(data.table(sample = ids, CH = ch$lambda, CA = ca$lambda, CY = meta$lambda_cy_rate))

# 66a2.3  Apply the thresholds separately for each context -----------------
# The historical edgeR fits keep every eligible gene including chrX and
# chrY. The descriptive panel requires all three contexts, autosomes and
# exclusion of the two Cre-associated regions.
rates <- list()
for (context in names(counts)) {
    x <- counts[[context]]
    n <- x$total_coverage
    s <- x$n_ch_sites
    m <- x$meth_reads
    stopifnot(min(s) >= 0, min(m) >= 0, all(n >= s), all(n >= m),
              all(s == round(s)), all(n == round(n)), all(m == round(m)))
    sites <- matrixStats::rowMins(s)
    coverage <- matrixStats::rowMins(n)
    keep <- sites >= min_sites & coverage >= min_calls
    names_here <- paste0(context, c("_pass","_min_sites","_min_cov","_mean_cov"))
    genes[, (names_here) := .(keep, sites, coverage, rowMeans(n))]
    rates[[context]] <- 100 * m / ifelse(n > 0, n, NA_real_)
    cat(context, sum(keep), "eligible genes across all chromosomes\n")
}
genes[, analysis := autosome & !cre & CH_pass & CA_pass & CY_pass]
rates$excess <- rates$CA - rates$CY
print(genes[, .N, by = .(CH_pass, CA_pass, CY_pass, analysis)])
example <- which(genes$gene_name == "Xkr4")
print(data.table(sample = ids, CA_n = ca$counts$total_coverage[example, ], CA_m = ca$counts$meth_reads[example, ],
                 CA_pct = rates$CA[example, ], CY_pct = rates$CY[example, ], difference = rates$excess[example, ]))

# 66a2.4  Save the count table separately from any fit or normalization ----
long <- rbindlist(lapply(seq_along(ids), function(i) {
    d <- data.table(gene_id = genes$gene_id, sample_id = ids[i])
    for (context in names(counts)) for (field in fields) {
        d[, (paste(context, field, sep = "_")) := counts[[context]][[field]][, i]]
    }
    d
}))
saveRDS(list(genes = genes, counts = counts, rates = rates,
             lambda = list(CH = ch$lambda, CA = ca$lambda, CY = meta$lambda_cy_rate)),
        file.path(out, "deep_observations.rds"))
write_precise(long, file.path(out, "deep_counts.tsv.gz"))
write_precise(genes[, .N, by = .(autosome, cre, CH_pass, CA_pass, CY_pass, analysis)], file.path(out, "coverage.tsv"))
fwrite(data.table(path = c(bed, cre_path, ch$files, ca$files)), file.path(out, "deep_count_inputs.tsv"), sep = "\t")
cat("Saved", nrow(long), "gene-library records and", sum(genes$analysis), "jointly eligible genes in", out, "\n")
