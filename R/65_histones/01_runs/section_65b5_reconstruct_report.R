# 65_histones/01_runs/section_65b5_reconstruct_report.R
# Can the measurements and DESeq2 choices account for every reported P12 H2AK119ub value?
# Unit    One region from the initial consensus, converted to a summit window in summit mode.
# Inputs  Independent 65a3–4 counts and centers, 65a6 assigned pairs and mm10 package blacklist.
# Outputs 65_histones/01_runs/early_ub/direct/<pass>/{decisions.tsv.gz,fit.rds,report.tsv.gz}.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65b5_reconstruct_report.R
# For the recentered comparison set HISTONE_COUNT=summit.

suppressPackageStartupMessages({library(DESeq2);library(GenomicRanges)})
source("shared/precision.R")
folder <- "65_histones/01_runs/early_ub"
stage <- Sys.getenv("HISTONE_COUNT","full")
stopifnot(stage %in% c("full","summit"))
out <- file.path(folder,"direct",stage)
dir.create(out,showWarnings=FALSE,recursive=TRUE)
samples <- read.delim(file.path(folder,"samples.tsv"))
ids <- samples$SampleID
data.table::setDTthreads(1L)
load(system.file("data/mm10.blacklist.RData",package="GreyListChIP"))

# 1. Select the stage-specific count and RPKM denominator. The
# extension pass uses end minus start. In the paired calculation
# both endpoints contribute. Neither denominator excludes chrM.
if (stage=="full") {
  d <- read.delim(file.path(folder,"direct/full_filter.tsv.gz"))
  x <- readRDS(file.path(folder,"direct/support.rds"))
  raw <- x$counts
  depth <- x$totals
  width <- d$end-d$start
} else {
  d <- read.delim(file.path(folder,"direct/summit_windows.tsv.gz"))
  x <- lapply(file.path(folder,"paired",paste0(ids,".rds")),readRDS)
  stopifnot(identical(ids,vapply(x,"[[","","sample")))
  raw <- do.call(cbind,lapply(x,"[[","summit_pairs"))
  colnames(raw) <- ids
  depth <- vapply(x,"[[",0,"paired")
  width <- d$end-d$start+1L
}
stopifnot(nrow(d)==nrow(raw),identical(colnames(raw),ids),all(width>0))
scale <- depth/mean(depth)
rpkm <- sweep(raw/(width/1000),2L,depth/1e6,"/")
signal <- apply(rpkm,1,max)

# 2. Three separate selection decisions precede fitting. At least
# one library reaches one RPKM. Filter the mm10 blacklist using
# the package's closed interval coordinates, then exclude peaks
# with no library having *more than one* raw observation.
query <- with(d,GRanges(chr,IRanges(start,end)))
chromosomes <- union(seqlevels(query),seqlevels(mm10.blacklist))
seqlevels(query) <- chromosomes
seqlevels(mm10.blacklist) <- chromosomes
excluded <- countOverlaps(query,mm10.blacklist,ignore.strand=TRUE)>0L
maximum <- apply(raw,1L,max)
limits <- data.frame(d[c("block","chr","start","end")],rpkm=signal,pass=signal>=1,
       blacklist=excluded,max_count=maximum,fit=signal>=1 & !excluded & maximum>1)
print(with(limits,table(pass,blacklist,fit)))
print(subset(limits,pass & !blacklist & !fit))
write_precise(limits,file.path(out,"decisions.tsv.gz"))
write_precise(as.data.frame(mm10.blacklist)[1:3],file.path(out,"blacklist.tsv"))

# 3. Retain row numbers within the post-blacklist population.
# The analysis fits the raw count with full-library size factors,
# a local dispersion fit, a Wald test and the simple mutant versus
# control contrast. The ashr posterior effect supplies Fold.
M <- raw[limits$fit,]
rownames(M) <- as.character(cumsum(limits$pass & !limits$blacklist)[limits$fit])
meta <- data.frame(row.names=ids,Condition=factor(samples$Condition,levels=c("ctrl","mut")))
dds <- DESeq2::DESeqDataSetFromMatrix(M,meta,~Condition)
DESeq2::sizeFactors(dds) <- scale
dds <- DESeq2::estimateDispersions(dds,fitType="local",quiet=TRUE)
dds <- DESeq2::nbinomWaldTest(dds,quiet=TRUE)
contrast <- c("Condition","mut","ctrl")
wald <- DESeq2::results(dds,contrast=contrast,lfcThreshold=0)
posterior <- DESeq2::lfcShrink(dds,contrast=contrast,lfcThreshold=0,res=wald,type="ashr")
fit <- list(raw=M,scale=scale,design=model.matrix(~Condition,meta),dispersion=DESeq2::dispersions(dds),
            wald=as.data.frame(wald),posterior=as.data.frame(posterior))
saveRDS(fit,file.path(out,"fit.rds"))

# 4. The report gives log2 of the mean normalized count, with a
# floor at zero. The positive Fold is a shrunken estimate. Keep
# missing probabilities in the fitted object, setting them to one
# for the report, then sort by adjusted and unadjusted probabilities.
normalized <- sweep(M,2L,scale,"/")
concentration <- function(x) pmax(log2(rowMeans(x)),0)
p <- posterior$pvalue
q <- posterior$padj
p[is.na(p)] <- 1
q[is.na(q)] <- 1
positions <- limits[limits$fit,]
report <- data.frame(seqnames=positions$chr,start=positions$start,end=positions$end,
  width=positions$end-positions$start+1L,strand="*",Conc=concentration(normalized),
  Conc_mut=concentration(normalized[,meta$Condition=="mut"]),
  Conc_ctrl=concentration(normalized[,meta$Condition=="ctrl"]),Fold=posterior$log2FoldChange,
  p.value=p,FDR=q)
report <- report[order(q,p),]
print(head(report,3))
print(with(report,table(FDR<.05,sign(Fold))))
write_precise(report,file.path(out,"report.tsv.gz"))
cat("Saved full denominator and model trace for",nrow(report),"positions in",out,"\n")
