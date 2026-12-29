# 65_histones/01_runs/section_65b_early_ub_models.R
# Do the two counting passes lead to the same P12 H2AK119ub discoveries?
# Unit    One autosomal or non-autosomal peak after the package filters.
# Inputs  65a full and recentered counts of the same four control and four mutant animals.
# Outputs 65_histones/01_runs/early_ub/<full or summit>/{fit.rds,report.tsv.gz,sizes.tsv,
#         counts.tsv.gz,support.tsv}. Set HISTONE_COUNT=summit for the 401 bp result.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65b_early_ub_models.R

suppressPackageStartupMessages({library(DiffBind);library(BiocParallel)})
source("shared/precision.R")
folder <- "65_histones/01_runs/early_ub"
stage <- Sys.getenv("HISTONE_COUNT","full")
stopifnot(stage %in% c("full","summit"))
out <- file.path(folder,stage)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
register(SerialParam())
data.table::setDTthreads(1L)
samples <- read.delim(file.path(folder,"samples.tsv"))
counted <- readRDS(file.path(folder,paste0(stage,".rds")))
initial <- readRDS(file.path(folder,"initial.rds"))
cat("P12 H2AK119ub",stage,"using DiffBind",as.character(packageVersion("DiffBind")),"\n")
print(counted)

# 1. Build the Condition contrast using all eight libraries.
# The default dba.analyze applies its genome blacklist, library
# normalization and DESeq2 fit. Save those states independently
# of the final report, which can exclude untestable rows.
selection <- dba.contrast(counted,categories=DBA_CONDITION,minMembers=2)
analyzed <- dba.analyze(selection,bParallel=FALSE)
print(analyzed)
scale <- dba.normalize(analyzed,bRetrieve=TRUE)
print(scale)
report <- as.data.frame(dba.report(analyzed,contrast=1,th=1,DataType=DBA_DATA_GRANGES))
saveRDS(list(object=analyzed,scale=scale,report=report),file.path(out,"fit.rds"))
stopifnot(all(c("seqnames","start","end","Conc_ctrl","Conc_mut","Fold","FDR") %in% names(report)))
report$seqnames <- as.character(report$seqnames)
report$strand <- as.character(report$strand)
write_precise(report,file.path(out,"report.tsv.gz"))

# 2. Check the column labels before extracting any peak. Separate
# counts of mates and fragments can have the same relative library
# sizes if every sample is affected by the same multiplier.
identity <- as.character(analyzed$class["ID",])
j <- match(identity,samples$SampleID)
stopifnot(!anyNA(j),!anyDuplicated(identity),length(j)==nrow(samples),
          all(analyzed$class["Condition",]==samples$Condition[j]))
sizes <- data.frame(sample=identity,genotype=samples$Condition[j],library=samples$library[j],
   total=as.numeric(scale$lib.sizes),factor=as.numeric(scale$norm.factors),
   expected=as.numeric(scale$lib.sizes/mean(scale$lib.sizes)))
print(sizes)
write_precise(sizes,file.path(out,"sizes.tsv"))

# 3. The raw Reads column is the measurement before normalization.
# The coordinates and library labels below define the rows of each
# subsequent model, including the approximated halving experiment.
peaks <- analyzed$peaks
same <- vapply(peaks,function(d) identical(d[,1:3],peaks[[1L]][,1:3]),logical(1))
if (!all(same)) stop("Mismatched peak coordinates at ",identity[which(!same)[1L]])
M <- do.call(cbind,lapply(peaks,function(d) d$Reads))
colnames(M) <- identity
regions <- as.data.frame(peaks[[1L]][,1:3])
names(regions) <- c("chr","start","end")
regions$chr <- as.character(regions$chr)
print(head(regions))
print(head(M,3))
write_precise(data.frame(regions,M),file.path(out,"counts.tsv.gz"))

# 4. Compare testable regions with each preceding population.
# A significant positive Fold indicates higher signal in mutants.
called <- report$FDR<.05
support <- data.frame(pass=stage,consensus=nrow(initial$binding),counted=nrow(counted$binding),
    in_model=nrow(M),reported=nrow(report),significant=sum(called),
    up=sum(called & report$Fold>0),down=sum(called & report$Fold<0),
    min_width=min(report$width),max_width=max(report$width))
print(support)
write_precise(support,file.path(out,"support.tsv"))
cat("Saved counts, normalizations, report and fitted object in",out,"\n")
print(sessionInfo())
