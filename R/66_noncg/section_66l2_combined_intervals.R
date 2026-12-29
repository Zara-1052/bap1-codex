# 66_noncg/section_66l2_combined_intervals.R
# Do the two group-average CH tracks follow equal-library deep gene changes?
# Unit  a gene, peak, ATAC zone or matched segment with shared CH observations
# Inputs  66l1 common-site arrays, 66c deep rates and 66e1 gene row identifiers
# Outputs  66_noncg/tables/combined_{inputs.tsv,qc.tsv,identity.tsv,intervals.rds}
# Working directory  research/R. Rscript 66_noncg/section_66l2_combined_intervals.R

suppressPackageStartupMessages(library(data.table))
source("shared/decimal_input.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
folder <- "66_noncg/combined"
base <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"new/noncg-combined")
chromosomes <- paste0("chr",c(1:19,"X","Y","M"))
pybw <- reticulate::import("pyBigWig",convert = FALSE)
os <- reticulate::import("os",convert = FALSE)

# 66l2.1  The complete file support includes X, Y and mitochondrial DNA
# All scientific query intervals are autosomal. The group tracks have
# no per-mouse coverage or weights, so a gene comparison is essential.
values <- lapply(chromosomes,function(ch) readRDS(file.path(folder,paste0(ch,".rds"))))
qc <- rbindlist(lapply(values,"[[","qc"))
stopifnot(identical(qc$chr,chromosomes),all(qc$n_common <= pmin(qc$n_ctrl,qc$n_mut)))
print(qc)
sources <- list()
for (genotype in c("ctrl","mut")) {
    path <- file.path(base,paste0("nonCG_",genotype,".bw"))
    track <- pybw$open(path)
    covered <- as.numeric(reticulate::py_to_r(track$header()[["nBasesCovered"]]))
    track$close()
    stopifnot(covered == sum(qc[[paste0("n_",genotype)]]))
    time <- reticulate::py_str(os$stat(path)$st_mtime_ns)
    sources[[genotype]] <- data.table(path,size = file.size(path),mtime_ns = time,n_covered = covered)
}
write_precise(rbindlist(sources),file.path(out,"combined_inputs.tsv"))
write_precise(qc,file.path(out,"combined_qc.tsv"))

# 66l2.2  Combine measured context totals before dividing by shared sites
# Each CG-free cytosine is included once per overlapping interval.
windows <- rbindlist(lapply(values[1:19],"[[","windows"))
for (field in c("n","ctrl","mut")) {
    add <- function(name) windows[[paste(name,field,sep = "_")]]
    ca <- add("CAC") + add("CAother")
    ch <- ca + add("CC") + add("CTC") + add("otherCT")
    windows[, (paste(c("CA","CH"),field,sep = "_")) := .(ca,ch)]
}
for (label in c("CAC","CAother","CC","CTC","otherCT","CA","CH")) {
    n <- windows[[paste0(label,"_n")]]
    stopifnot(min(n) >= 0,all(windows[[paste0(label,"_ctrl")]] <= n+1e-6),
              all(windows[[paste0(label,"_mut")]] <= n+1e-6))
}
stopifnot(!anyDuplicated(windows,by = c("chr","feature","row")))
saveRDS(windows,file.path(out,"combined_intervals.rds"))
print(windows[,.N,by = feature])

# 66l2.3  Compare site-mean and equal-library estimates in the same genes
# The gene ID includes its Ensembl version. Recover the historical
# twelve-digit text handoff for the independently calculated deep means.
regions <- readRDS(file.path(out,"pilot_regions.rds"))[feature == "gene",.(row,gene_id)]
genes <- windows[feature == "gene"]
genes <- regions[genes,on = "row"]
wanted <- c("gene_id","analysis","CH_ctrl","CH_mut","CH_d_raw","CA_ctrl","CA_mut","CA_d_raw")
deep <- as.data.table(tsv_decimal(file.path(out,"deep_gene.tsv.gz"),wanted))
deep <- deep[analysis == TRUE]
setnames(deep,wanted[-(1:2)],paste0(wanted[-(1:2)],"_deep"))
stopifnot(!anyDuplicated(genes$gene_id),!anyDuplicated(deep$gene_id),all(deep$gene_id %in% genes$gene_id))
common <- merge(genes,deep,by = "gene_id",sort = FALSE)
stopifnot(nrow(common) == nrow(deep))
metrics <- list()
for (name in c("CA","CH")) for (field in c("ctrl","mut","delta")) {
    amount <- function(x) common[[paste(name,x,sep = "_")]]
    site <- if (field == "delta") amount("mut") - amount("ctrl") else amount(field)
    value <- 100*site / amount("n")
    average <- amount(if (field == "delta") "d_raw_deep" else paste0(field,"_deep"))
    stopifnot(all(is.finite(value)),all(is.finite(average)))
    id <- paste(name,field)
    metrics[[id]] <- data.table(context = name,field,n = nrow(common),pearson = cor(value,average),
                rho = cor(value,average,method = "spearman"),median_abs_error_pp = median(abs(value-average)),
                mean_pooled = mean(value),mean_deep = mean(average))
}
agreement <- rbindlist(metrics)
print(agreement)
stopifnot(all(agreement$pearson >= .90))
write_precise(agreement,file.path(out,"combined_identity.tsv"))
cat("Saved",nrow(windows),"intervals and",nrow(common),"independently matched genes in",out,"\n")
