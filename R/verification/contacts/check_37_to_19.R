# Rscript verification/contacts/check_37_to_19.R
# Localize final-digit differences at the boundary between sections 37e
# and 19d. Keep the original R measurements intact. Reproduce the older
# uniform expectation kernel on exactly the original paired chromosomes.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "37_nuclear/tables"
source("verification/contacts/rebuilt_references.R")
prior <- reference_directory(37)
np <- reticulate::import("numpy", convert = FALSE)
cases <- data.table(gid = paste0("ENSMUSG000000", c("42284","23999","22321","38860","32418")),
          study = c("public_unmasked","public_unmasked","lab100","lab100","lab25"),
          prefix = c("d14_ctrl","d14_ctrl","P13","adult","P13"),
          scale = c(rep("balanced", 4L), "raw"), outcome = c("supply","supply","supply","preference ratio","supply"))
subset <- Sys.getenv("HIC_TRACE_STUDY","")
if(nzchar(subset)) cases <- cases[study==subset]
stopifnot(nrow(cases)>0L)
genes <- fread("19_long_genes/tables/genes.tsv.gz")
rows <- list()
for (tag in unique(cases$study)) {
    grid <- readRDS(file.path(out, paste0(tag, "_grid.rds")))
    chosen <- cases[study == tag]
    for (id in grid$sources$sample) {
        test <- chosen[startsWith(id, prefix)]
        if (!nrow(test)) next
        diagnostics <- paste(tag, id, sep = "/")
        stem <- file.path(out, "network", diagnostics)
        ref <- file.path(prior, diagnostics)
        blocks <- readRDS(paste0(stem, "_blocks.rds"))
        run <- readRDS(paste0(stem, ".rds"))
        reference <- read_npz(paste0(ref, ".npz"))
        for (k in seq_len(nrow(test))) {
            source <- test[k]
            gene <- genes[gid == source$gid]
            i <- which(run$chrom == gene$chrom & run$start < gene$end & run$end > gene$start)
            chr <- match(gene$chrom, blocks$chrom)
            stopifnot(length(i) > 0L)
            targets <- if (source$outcome == "supply") "enh" else c("enh","gene")
            normalize <- function(z) {
                n <- z$size[, 14L]
                z[[source$scale]][, , 14L, 14L] / outer(n, n)
            }
            numpy_product <- function(x, y) array_from_file(np$matmul(np$ascontiguousarray(x), np$ascontiguousarray(y)))
            uniform <- normalize(blocks) %*% blocks$size
            source_kernel <- numpy_product(normalize(blocks), blocks$size)
            prior_kernel <- numpy_product(normalize(reference), reference$size)
            fields <- c("start", "end", unlist(lapply(targets, function(target) {
                paste(source$scale, c("observed","expected","conditional"), target, sep = "_")
            })))
            old <- as.data.table(read_parquet(paste0(ref, ".parquet"), columns = fields))[i]
            stopifnot(all(old$start == run$start[i]), all(old$end == run$end[i]))
            for (target in targets) {
                column <- match(target, blocks$names)
                read_value <- function(table, metric) table[[paste(source$scale, metric, target, sep = "_")]]
                obs <- read_value(run, "observed")[i]
                exp <- read_value(run, "expected")[i]
                cond <- read_value(run, "conditional")[i]
                prior_obs <- read_value(old, "observed")
                prior_exp <- read_value(old, "expected")
                prior_cond <- read_value(old, "conditional")
                stopifnot(all(exp == uniform[chr, column]), all(prior_exp == prior_kernel[chr, column]))
                rows[[paste(tag,id,k,target)]] <- data.table(study = tag, sample = id, gene = gene$name,
                    gid = gene$gid, chrom = gene$chrom, start = run$start[i], end = run$end[i], target,
                    overlap = pmin(run$end[i], gene$end) - pmax(run$start[i], gene$start),
                    raw_obs = obs, prior_obs, raw_expected = exp, prior_exp, raw_conditional = cond, prior_cond,
                    observed_shift = obs - prior_obs, expected_shift = exp - prior_exp,
                    conditional_shift = cond - prior_cond, dot_product_only = exp - source_kernel[chr, column],
                    paired_total_only = source_kernel[chr, column] - prior_exp)
            }
        }
    }
}
record <- rbindlist(rows)
print(record[, .(bins = .N, observed = max(abs(observed_shift)), conditional = max(abs(conditional_shift)),
                 uniform = max(abs(expected_shift)), multiplication = max(abs(dot_product_only)),
                 input_block = max(abs(paired_total_only))), by = .(gene, study, target)])
name <- if(nzchar(subset)) paste0("37_to_19_",subset,".tsv") else "37_to_19.tsv"
write_precise(record,file.path("verification/contacts/rebuilt",name))
cat("Saved source bins, widths and numerical differences in",name,"\n")
