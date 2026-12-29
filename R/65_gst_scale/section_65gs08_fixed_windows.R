# 65_gst_scale/section_65gs08_fixed_windows.R
# Is the balance of adult gains and losses robust to the chosen exposure?
# Unit    A February autosomal window across ten or fourteen adult libraries.
# Inputs  65ga08 raw q15 inserts and 65gs07 exposures.
# Outputs 65_gst_scale/tables/ models/*.rds, deseq_summary.tsv, model_libraries.tsv.
# From research/R on EC2 in diffbind run
# Rscript 65_gst_scale/section_65gs08_fixed_windows.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
folder <- file.path(scale_tables,"models")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
samples <- read.delim(file.path(scale_tables,"study_exposures.tsv"),colClasses=c(batch="character"))
counts <- gst_counts("feb","q15")
rownames(counts) <- gst_region("feb")$peak_id
stopifnot(identical(samples$track,colnames(counts)))

# 1. Hold raw counts fixed while changing the scaling assumption.
# The primary analysis includes July and September. The September
# analysis keeps July and the April adults available for assessment.
sets <- list(fall2025=samples$stage=="adult" & samples$batch %in% c("250724","250917"),
             b250917=samples$stage=="adult" & samples$batch=="250917")
models <- rbind(
  data.frame(set="fall2025",scale=c("diffbind_full","share_q30u","aut_q15","background","percentile","rle_peaks"),
             design="cond"),
  data.frame(set="fall2025",scale=c("diffbind_full","share_q30u","percentile"),design="batch_cond"),
  data.frame(set="b250917",scale=c("diffbind_full","share_q30u","percentile"),design="cond"),
  data.frame(set="fall2025",scale=c("outside","percentile_full"),design="cond"))
models$id <- with(models,paste(set,scale,design,sep="__"))
print(models)
print(table(samples$batch[sets$fall2025],samples$genotype[sets$fall2025]))

# 2. The geometric mean of each supplied size vector is one,
# unlike the arithmetic centering in 65gb04. For median-of-ratios
# DESeq2 estimates the size factors from the observed windows.
window_effect <- function(i) {
  spec <- models[i,]
  d <- samples[sets[[spec$set]],]
  rownames(d) <- d$track
  d$Condition <- factor(d$genotype,levels=c("ctrl","mut"))
  d$batch <- factor(d$batch)
  x <- counts[,d$track,drop=FALSE]
  formula <- if (spec$design=="cond") ~Condition else ~batch+Condition
  design <- model.matrix(formula,d)
  stopifnot(qr(design)$rank==ncol(design))
  if(i==1L) print(design)
  dds <- DESeqDataSetFromMatrix(x,d,formula)
  if(spec$scale=="rle_peaks") {
    dds <- estimateSizeFactors(dds)
  } else {
    raw <- d[[paste0("sf_",spec$scale)]]
    if (any(!is.finite(raw) | raw<=0)) {print(d);stop("Invalid library exposure")}
    sizeFactors(dds) <- raw/exp(mean(log(raw)))
  }
  dds <- estimateDispersions(dds,fitType="local",quiet=TRUE)
  dds <- nbinomWaldTest(dds,quiet=TRUE)
  r <- results(dds,contrast=c("Condition","mut","ctrl"))
  table <- data.frame(peak_id=as.integer(rownames(x)),log2FC=r$log2FoldChange,lfcSE=r$lfcSE,stat=r$stat,
        pvalue=ifelse(is.na(r$pvalue),1,r$pvalue),padj=ifelse(is.na(r$padj),1,r$padj),baseMean=r$baseMean,
        missing_p=is.na(r$pvalue),missing_q=is.na(r$padj))
  sf <- sizeFactors(dds)
  fit <- list(table=table,design=design,factors=sf,dispersion=dispersions(dds),filter=S4Vectors::metadata(r))
  saveRDS(fit,file.path(folder,paste0(spec$id,".rds")))
  summary <- data.frame(spec,n_windows=nrow(table),
       up=sum(table$padj<threshold & table$log2FC>0,na.rm=TRUE),
       down=sum(table$padj<threshold & table$log2FC<0,na.rm=TRUE),
       median_log2FC=median(table$log2FC,na.rm=TRUE),
       sf=paste(sprintf("%s=%.4f",names(sf),sf),collapse=";"))
  cat(spec$id,summary$up,"gains and",summary$down,"losses\n")
  list(summary=summary,library=data.frame(id=spec$id,track=names(sf),sf=sf))
}

# 3. Inspect the full-depth fit first. The final two comparisons
# separately test a corrected background and the factor precision
# before the historical TSV round trip.
first <- window_effect(1L)
print(first$library)
rest <- parallel::mclapply(2:nrow(models),window_effect,mc.cores=workers,mc.preschedule=FALSE)
fits <- c(list(first),rest)
failed <- which(!vapply(fits,is.list,TRUE))
if(length(failed)) {print(models[failed,]);print(fits[[failed[1]]]);stop("Fixed-window fit failed")}
summary <- do.call(rbind,lapply(fits,"[[","summary"))
libraries <- do.call(rbind,lapply(fits,"[[","library"))
print(summary[,c("set","scale","design","up","down","median_log2FC")])
write_precise(summary,file.path(scale_tables,"deseq_summary.tsv"))
write_precise(libraries,file.path(scale_tables,"model_libraries.tsv"))
cat("Saved complete site-level GST model estimates in",folder,"\n")
print(sessionInfo())
