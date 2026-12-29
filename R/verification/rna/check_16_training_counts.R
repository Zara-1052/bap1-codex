# From research/R in mariner_env run   Rscript verification/rna/check_16_training_counts.R
# Check the retained artificial example separately from the external RNA measurements.
suppressPackageStartupMessages(library(edgeR))
source("verification/rna/check_table.R")
root <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/perturbation_rna/synthetic_edgeR/results")
original <- file.path(root,"public_de")
new <- "verification/rna/16_synthetic"
logs <- "../investigations/perturbation_rna/logs"
inputs <- c("public_contrast_membership.tsv","star_counts_primary.tsv.gz")
hashes <- function(folder) vapply(file.path(folder,inputs),function(path)
  digest::digest(file = path,algo = "sha256",serialize = FALSE),character(1),USE.NAMES = FALSE)
archived <- hashes(root)
frozen <- hashes("verification/rna/inputs/16_synthetic")
print(data.frame(inputs,archived))
stopifnot(identical(archived,frozen))
baseline <- readRDS(file.path(original,"synthetic_fit.rds"))
fit <- readRDS(file.path(new,"synthetic_fit.rds"))
print(names(baseline))
bits <- vapply(names(fit),function(name) identical(fit[[name]],baseline[[name]],num.eq = FALSE),logical(1))
print(bits)
if (!all(bits)) print(head(all.equal(fit,baseline,tolerance = 0)))
checks <- lapply(c("synthetic_effects.tsv.gz","synthetic_logCPM.tsv.gz","synthetic_normalization.tsv"),
  function(filename) {
    observed <- read_check(file.path(new,filename))
    expected <- read_check(file.path(original,filename))
    compare_sheet(observed,expected,filename,atol = 1e-9,rtol = 1e-10,hits = c("FDR","QL_FDR"),
                  signed = c("logFC","QL_logFC","mean_logCPM_difference"))
  })
write_checks(do.call(rbind,checks),"verification/rna/16_synthetic.tsv")
line <- readLines(file.path(logs,"implementation_r_fit.log"))
d <- read.delim(file.path(new,"synthetic_effects.tsv.gz"))
labels <- c(sprintf("genes tested %d all annotation genes %d",nrow(d),nrow(fit$dge$counts)),
            sprintf("LRT q<0.01 %d QL q<0.01 %d",sum(d$FDR < .01),sum(d$QL_FDR < .01)))
for (label in labels) stopifnot(any(grepl(label,line,fixed = TRUE)))
cat(labels,sep = "\n")
stopifnot(identical(names(fit),names(baseline)),all(bits))
