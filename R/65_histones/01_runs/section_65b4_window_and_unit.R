# 65_histones/01_runs/section_65b4_window_and_unit.R
# Does changing the unit or changing the geometry matter more at the same P12 peaks?
# Unit    A merged SEACR interval with its one matched summit window.
# Inputs  65a3–6 measured reads and pairs, 65b retained populations after package filtering.
# Outputs 65_histones/01_runs/early_ub/factorial/ matched_keys.tsv.gz, four counts,
#         eight local-dispersion fits and call totals at both test populations.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65b4_window_and_unit.R

suppressPackageStartupMessages(library(DESeq2))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
folder <- "65_histones/01_runs/early_ub"
out <- file.path(folder,"factorial")
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
samples <- read.delim(file.path(folder,"samples.tsv"))
ids <- samples$SampleID
full <- read.delim(file.path(folder,"direct/full_filter.tsv.gz"))
summit <- read.delim(file.path(folder,"direct/summit_windows.tsv.gz"))
centers <- read.delim(file.path(folder,"direct/centers.tsv.gz"))
support <- readRDS(file.path(folder,"direct/support.rds"))
counts <- lapply(file.path(folder,"paired",paste0(ids,".rds")),readRDS)
stopifnot(identical(ids,vapply(counts,"[[","","sample")),identical(colnames(support$counts),ids),
          identical(centers$block,full$block),!anyDuplicated(centers$region))
meta <- data.frame(row.names=ids,cond=factor(samples$Condition,levels=c("ctrl","mut")))

# 1. The full pass used 125 bp extensions. The summit pass used
# paired reads and the aligned portions of the two ends. Use the
# same MAPQ, sample order, size ratios and local Wald fit for all
# four combinations, including the two missing counterfactuals.
collect <- function(field) {
  x <- do.call(cbind,lapply(counts,"[[",field))
  colnames(x) <- ids
  x
}
measurements <- list(full_reads=support$counts,full_pairs=collect("full_pairs"),
     summit_reads=collect("summit_reads"),summit_pairs=collect("summit_pairs"))
pairs <- vapply(counts,"[[",0,"paired")
stopifnot(all(pairs*2==support$totals))
size <- pairs/mean(pairs)
print(data.frame(id=ids,pairs,reads=support$totals,factor=size))
print(vapply(measurements,sum,0))

# 2. The two original filters discard different rows. Preserve
# both original test universes, then restrict to the same parent
# peaks in a separate sensitivity. More than one full peak per
# recentered window would invalidate this matched comparison.
keys <- function(area) {
  measured <- read.delim(file.path(folder,area,"counts.tsv.gz"))
  stopifnot(!anyDuplicated(bed_key(measured)))
  bed_key(measured)
}
full_kept <- keys("full")
summit_kept <- keys("summit")
j <- match(centers$region,summit$block)
stopifnot(!anyNA(j),!anyDuplicated(j))
units <- data.frame(block=full$block,full=bed_key(full),summit=bed_key(summit)[j])
units$full_kept <- units$full %in% full_kept
units$summit_kept <- units$summit %in% summit_kept
units$common <- units$full_kept & units$summit_kept
print(table(units$full_kept,units$summit_kept))
write_precise(units,file.path(out,"matched_keys.tsv.gz"))
saveRDS(measurements,file.path(out,"measurements.rds"))

# 3. Re-estimate dispersions on the relevant region population.
# The reported signs below use unshrunk Wald coefficients.
# The reported laboratory tables use shrunken effects.
compare <- function(name,population) {
  summit_model <- startsWith(name,"summit")
  d <- measurements[[name]]
  if (summit_model) d <- d[j,,drop=FALSE]
  include <- if (summit_model) units$summit_kept else units$full_kept
  if (population=="common") include <- units$common
  d <- d[include,,drop=FALSE]
  rownames(d) <- as.character(units$block[include])
  dds <- DESeq2::DESeqDataSetFromMatrix(d,meta,~cond)
  DESeq2::sizeFactors(dds) <- size
  dds <- DESeq2::estimateDispersions(dds,fitType="local",quiet=TRUE)
  dds <- DESeq2::nbinomWaldTest(dds,quiet=TRUE)
  test <- DESeq2::results(dds,contrast=c("cond","mut","ctrl"))
  fitted <- as.data.frame(test)
  called <- !is.na(fitted$padj) & fitted$padj<.05
  model <- list(result=fitted,dispersion=DESeq2::dispersions(dds),sizes=size,metadata=meta,
                design=model.matrix(~cond,meta),threshold=S4Vectors::metadata(test)$filterThreshold)
  saveRDS(model,file.path(out,paste0(name,"_",population,".rds")))
  data.frame(name,population,n=nrow(d),low_or_missing=sum(is.na(fitted$padj)),
     calls=sum(called),up=sum(called & fitted$log2FoldChange>0),
     down=sum(called & fitted$log2FoldChange<0),
     median_abs=median(abs(fitted$log2FoldChange),na.rm=TRUE))
}
first <- compare("full_reads","release")
print(first)
summary <- list()
for (population in c("release","common")) for (name in names(measurements)) {
  result <- if (name=="full_reads" && population=="release") first else compare(name,population)
  summary[[paste(name,population)]] <- result
  print(result)
}
write_precise(do.call(rbind,summary),file.path(out,"calls.tsv"))
cat("Saved real end and template contrasts for both interval choices in",out,"\n")
