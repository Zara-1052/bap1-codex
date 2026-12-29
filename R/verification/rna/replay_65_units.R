# Independent count check for 65b4 on the two new counting combinations.
# Set HISTONE_LIBRARY to a single sample. From research/R in diffbind
# Rscript verification/rna/replay_65_units.R
suppressPackageStartupMessages({library(DiffBind);library(BiocParallel)})
register(SerialParam())
folder <- "65_histones/01_runs/early_ub"
out <- "verification/rna/iterations/65_early_ub/other_units"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- read.delim(file.path(folder,"samples.tsv"))
id <- Sys.getenv("HISTONE_LIBRARY","ctrl1")
i <- match(id,samples$SampleID)
stopifnot(!is.na(i))
file <- samples$bamReads[i]
bed <- c("chr","start","end")
full <- read.delim(file.path(folder,"full_filter.tsv.gz"))[bed]
centred <- read.delim(file.path(folder,"summit_windows.tsv.gz"))[bed]
print(file)
single <- DiffBind:::cpp_count_reads(bamfile=file,insertLength=125L,fileType=DBA_READS_DEFAULT,
    bufferSize=1000000L,intervals=centred,bWithoutDupes=FALSE,summits=0L,minMappingQual=15L,minVal=0L)
pairs <- DiffBind:::pv.getCountsLowMem(bamfile=file,intervals=full,bWithoutDups=FALSE,
    mode="IntersectionNotEmpty",yieldSize=500000L,singleEnd=FALSE,fragments=FALSE,
    params=NULL,minCount=0L,minQC=15L,interfeature=TRUE)
print(c(centred=sum(single$counts),full=sum(pairs$counts)))
saveRDS(list(peak=as.numeric(pairs$counts),summit=as.numeric(single$counts),
             reads=single$libsize,pairs=pairs$libsize),file.path(out,paste0(id,".rds")))
