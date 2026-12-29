# 29_polycomb/section_29w01_window_rna.R
# How much nuclear RNA is measured at each active H2AK119ub gain and on its two flanks?
# Unit    One unstranded RNA fragment touching a local or side interval.
# Inputs  29a3 and 29c10 positions, 34a–b mapped adult RNA libraries and paired STAR BAMs.
# Outputs 29_polycomb/tables/window_rna/ counts, sample identities, SAF and assignment summaries.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29w01_window_rna.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/window_rna"
raw <- file.path(out,"featureCounts")
dir.create(raw,recursive=TRUE,showWarnings=FALSE)
counter <- file.path(Sys.getenv("CLEAVE_PREFIX","/home/ubuntu/miniconda3/envs/cleave"),"bin/featureCounts")
labels <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7L),1:7)
library_map <- fread("34_regional/tables/rna_bin_library_map.tsv")
depth <- fread("34_regional/tables/rna_bin_libraries.tsv")
masks <- readRDS("29_coding/tables/masks.rds")
summits <- readRDS("29_polycomb/tables/eligibility/summits.rds")
flanks <- readRDS("29_coding/tables/count_regions.rds")$flanks
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 29w01.1  Preserve the wider, 5,037-site local population ----
# The eligible left and right flanks are a separate set of 4,437
# sites. The local centre base is included, giving a width of 4,001.
sites <- summits[active==TRUE,.(landmark,chrom,start=center-2000L,end=center+2001L,
                                 region="local",side="both")]
ranges <- rbind(sites,flanks[,.(landmark,chrom,start,end,region,side)])
ranges[,id:=paste(region,side,landmark,sep="_")]
stopifnot(!anyDuplicated(ranges$id),all(clear_of_masks(ranges,masks)),all(ranges$start>=0L))
annotation <- ranges[,.(GeneID=id,Chr=chrom,Start=start+1L,End=end,Strand="+")]
saf <- file.path(out,"regions.saf")
fwrite(annotation,saf,sep="\t")
print(ranges[,.(windows=.N,bp=unique(end-start)),by=.(region,side)])

# 29w01.2  Pair sample names by age and sex before assignment ----
# Preserve the 25 kb effective library depths even though the
# intervals measured here differ from that normalization panel.
metadata <- depth[match(labels,sample)]
files <- library_map[match(labels,te_sample)]
stopifnot(identical(files$te_sample,metadata$sample),all(files$stage=="adult"),
          all(metadata$age_days[1:7]==metadata$age_days[8:14]),all(metadata$sex[1:7]==metadata$sex[8:14]),
          all(file.exists(files$path)),all(file.exists(paste0(files$path,".bai"))))
write_precise(metadata,file.path(out,"window_rna_metadata.tsv"))
print(metadata[,.(sample,age_days,sex,effective)])

# 29w01.3  Count overlapping properly mapped read pairs ----
# Require both ends mapped and at least one mate with MAPQ >= 30.
# Exclude multimappers. Count every touched interval once per fragment.
# This allows a fragment to support more than one region. The assay
# is unstranded in this comparison. Section 29w02 assigns CIGAR blocks
# in R independently and inspects the highest covered windows.
count_pair <- function(i) {
  indices <- c(i,i+7L)
  paths <- files$path[indices]
  destination <- file.path(raw,paste0("run",i,".counts.txt"))
  args <- c("-p","--countReadPairs","-B","-Q","30","-O","-F","SAF","-a",shQuote(saf),
            "-s","0","--tmpDir",shQuote(tempdir()),"-T","1","-o",shQuote(destination),shQuote(paths))
  cat(counter,paste(args,collapse=" "),"\n")
  stamp <- data.table(sample=labels[indices],path=paths,bytes=file.size(paths),sha256=fingerprint(paths))
  status <- system2(counter,args)
  if (status!=0L) stop("featureCounts failure for ",labels[i])
  observed <- fread(destination,skip=1L,check.names=FALSE)
  qc <- fread(paste0(destination,".summary"),check.names=FALSE)
  stopifnot(identical(observed$Geneid,annotation$GeneID),all(observed$Chr==annotation$Chr),
            all(observed$Start==annotation$Start & observed$End==annotation$End),
            all(observed$Length==annotation$End-annotation$Start+1L),
            identical(tail(names(observed),2L),paths),identical(tail(names(qc),2L),paths))
  setnames(observed,paths,labels[indices])
  setnames(qc,paths,labels[indices])
  measured <- observed[,labels[indices],with=FALSE]
  stopifnot(all(colSums(measured)>as.numeric(qc[Status=="Assigned",!"Status"])))
  list(counts=measured,qc=qc,inputs=stamp)
}
runs <- parallel::mclapply(1:7,count_pair,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(runs,is.list,TRUE))
if (length(failed)) stop("Inspect sample pair ",failed[1]," ",runs[[failed[1]]])
counts <- do.call(cbind,lapply(runs,"[[","counts"))
qc <- runs[[1L]]$qc[,.(Status)]
for (run in runs) {
  stopifnot(identical(run$qc$Status,qc$Status))
  qc <- cbind(qc,run$qc[,!"Status"])
}
write_precise(cbind(ranges,counts[,..labels]),file.path(out,"window_rna_counts.tsv.gz"))
write_precise(qc[,c("Status",labels),with=FALSE],file.path(out,"window_rna_qc.tsv"))
write_precise(rbindlist(lapply(runs,"[[","inputs")),file.path(out,"bam_files.tsv"))
cat("Saved",nrow(ranges),"windows and",length(labels),"libraries in",out,"\n")
