# 64_atac/section_64l3_fragment_definition.R
# Why do the two fragment recounts disagree even under the same library-size hypothesis?
# Unit    An autosomal full peak in the later realignments at the historical coordinates.
# Inputs  64d eligible proper templates, 64g direct alignments, 64h2 and 64l stored endpoint fits.
# Outputs 64_atac/read_models/definitions/{calls,transitions,sample_counts}.tsv and six fitted models.
# From research/R in R_env run   Rscript 64_atac/section_64l3_fragment_definition.R

suppressPackageStartupMessages(library(DESeq2))
source("shared/precision.R")
source("64_atac/accessibility_models.R")
folder <- "64_atac/tables"
out <- "64_atac/read_models/definitions"
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
peaks <- read.delim(file.path(folder,"counts_fullpeak_q15.tsv.gz"))
lab <- read.delim(file.path(folder,"universe_fullpeak_autosomal.tsv.gz"))
sample <- read.delim(file.path(folder,"libraries.tsv"))
depth <- read.delim(file.path(folder,"libsizes.tsv"))
counts <- readRDS(file.path(folder,"alignment_matrices.rds"))
ids <- sample$library
keys <- paste0("r",peaks$rid)
meta <- data.frame(row.names=ids,geno=factor(sample$genotype,levels=c("ctrl","mut")))
stopifnot(identical(ids,depth$library),identical(peaks$rid,lab$rid))
sizes <- ifelse(sample$date==250310,depth$reads_q15_all,depth$reads_q15_proper_all)
factors <- list(geometric=geometric_one(sizes/2),arithmetic=mean_one(sizes))
print(data.frame(library=ids,factors))

# 1. All three matrices refer to the same peaks. The first uses
# the entire outer span with both mates passing Q15. The second
# counts an overlapping Q15 end on proper pairs. The third allows
# non-proper pairs and accepts Q15 on either mate. Measure both
# increases and decreases since the first two rules need not nest.
outer <- as.matrix(peaks[ids])
rownames(outer) <- keys
matrix_set <- list(outer=outer,proper_end=counts$proper_frags[keys,],either_end=counts$frags[keys,])
for (m in matrix_set) stopifnot(identical(rownames(m),keys),identical(colnames(m),ids))
sample_counts <- data.frame(library=ids,
   outer=colSums(outer),proper=colSums(matrix_set$proper_end),either=colSums(matrix_set$either_end),
   proper_lower=colSums(matrix_set$proper_end<outer),proper_higher=colSums(matrix_set$proper_end>outer),
   extra=colSums(matrix_set$either_end-matrix_set$proper_end))
print(sample_counts)
write_precise(sample_counts,file.path(out,"sample_counts.tsv"))

# 2. Fit every count definition under both mean conventions with
# exactly the same Wald contrast. Retain all probabilities, estimates
# and signs. This is a sensitivity analysis added to the two audits.
models <- summary <- list()
for (scale in names(factors)) for (unit in names(matrix_set)) {
  label <- paste(scale,unit,sep="_")
  model <- fit_accessibility(matrix_set[[unit]],meta,~geno,factors[[scale]],contrast=TRUE)
  saveRDS(model,file.path(out,paste0(label,".rds")))
  summary[[label]] <- data.frame(scale,unit,threshold=model$threshold,accessibility_calls(model,lab))
  models[[label]] <- model$values
  cat(label,summary[[label]]$sig,"calls\n")
}
summary <- do.call(rbind,summary)
print(summary[c("scale","unit","sig","up","down")])
write_precise(summary,file.path(out,"calls.tsv"))

# 3. Trace both historical endpoints and each intermediate change.
# A net increase can conceal a larger turnover of significant calls.
models$outer_historical <- readRDS("64_atac/models/fullpeak/guessed.rds")$values
models$pairs_historical <- readRDS("64_atac/read_models/reported/as_run_guess_frags_autosomal.rds")$values
compare <- function(before,after) {
  a <- models[[before]]
  b <- models[[after]]
  selected <- !is.na(a$padj) & a$padj<.05
  updated <- !is.na(b$padj) & b$padj<.05
  delta <- b$log2FoldChange-a$log2FoldChange
  data.frame(before,after,starting=sum(selected),ended=sum(updated),
    retained=sum(selected & updated),added=sum(!selected & updated),lost=sum(selected & !updated),
    reversals=sum(selected & updated & sign(a$log2FoldChange)!=sign(b$log2FoldChange)),
    effect_missing_changed=sum(xor(is.na(a$log2FoldChange),is.na(b$log2FoldChange))),
    maximum_lfc_change=max(abs(delta),na.rm=TRUE),median_lfc_change=median(delta,na.rm=TRUE))
}
changes <- rbind(compare("outer_historical","geometric_outer"),
    compare("geometric_outer","arithmetic_outer"),
    compare("arithmetic_outer","arithmetic_proper_end"),
    compare("arithmetic_proper_end","arithmetic_either_end"),
    compare("arithmetic_either_end","pairs_historical"),
    compare("geometric_outer","geometric_proper_end"),
    compare("geometric_proper_end","geometric_either_end"),
    compare("geometric_either_end","arithmetic_either_end"),
    compare("outer_historical","pairs_historical"))
print(changes)
write_precise(changes,file.path(out,"transitions.tsv"))
cat("Saved contrast, scaling and template comparisons in",out,"\n")
