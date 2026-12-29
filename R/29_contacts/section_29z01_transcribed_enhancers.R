# 29_contacts/section_29z01_transcribed_enhancers.R
# Do any previously transcribed enhancers around Zic1 and Zic4 follow both genes?
# Unit    one published enhancer and target-gene pair, preserving unassigned enhancers
# Inputs  Ramirez supplemental data 8–11 in mm9 and two reciprocal mm9/mm10 chains
# Outputs 29_contacts/tables/ source identities, coordinates and ramirez_zic.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z01_transcribed_enhancers.R

suppressPackageStartupMessages(library(rtracklayer))
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_contacts/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- file.path(work,"retained/polycomb/ramirez")
reference <- file.path(work,"reference_data")
chain_names <- c("mm9ToMm10.over.chain","mm10ToMm9.over.chain")
files <- sprintf("12864_2023_9368_MOESM%d_ESM.txt",8:11)
urls <- paste0("https://pmc-oa-opendata.s3.amazonaws.com/PMC10291752.1/",files)
region <- c(90000000L,92000000L)

# 29z01.1  Identify all four supplements and select the chromosome 9 neighborhood ----
# Coordinates and correlations come from different tables. N/A in
# the published correlation field is an unavailable measurement.
paths <- c(file.path(folder,files),file.path(reference,chain_names))
sources <- data.table(name=basename(paths),url=c(urls,NA_character_,NA_character_),
                      bytes=file.size(paths),sha256=vapply(paths,digest::digest,"",algo="sha256",file=TRUE))
print(sources[,.(name,bytes)])
fwrite(sources,file.path(out,"ramirez_sources.tsv"),sep="\t",na="NA")
robust <- fread(paths[2],na.strings=c("NA","N/A"))
targets <- fread(paths[4],na.strings=c("NA","N/A"))
names(targets) <- c("TE","target","r","p","cerebellar")
region_mm9 <- robust[Chromosome=="chr9" & End>region[1] & Start<region[2]]
setnames(region_mm9,c("mm9_chrom","mm9_start","mm9_end","TE","cluster"))
stopifnot(!anyDuplicated(region_mm9$TE),is.numeric(targets$r),is.numeric(targets$p))
cat(sprintf("%d of %d robust transcribed enhancers meet the mm9 region\n",nrow(region_mm9),nrow(robust)))

# 29z01.2  Require a unique round trip for both plausible start conventions ----
# liftOver expects a closed one-based interval. Treat stored values
# first as BED starts, then repeat treating them as one-based starts.
forward <- rtracklayer::import.chain(paths[5])
reverse <- rtracklayer::import.chain(paths[6])
one_alignment <- function(input,chain) {
  hits <- rtracklayer::liftOver(input,chain)
  if (any(lengths(hits)!=1L)) {
    print(input[lengths(hits)!=1L])
    stop("Missing or nonunique orthologous range")
  }
  unlist(hits,use.names=FALSE)
}
convert <- function(offset) {
  original <- GRanges(region_mm9$mm9_chrom,IRanges(region_mm9$mm9_start+offset,region_mm9$mm9_end),strand="+")
  lifted <- one_alignment(original,forward)
  returned <- one_alignment(lifted,reverse)
  stopifnot(all(as.character(seqnames(original))==as.character(seqnames(returned))),
            all(strand(original)==strand(returned)),
            all(start(original)==start(returned)),all(end(original)==end(returned)))
  data.table(TE=region_mm9$TE,offset,chrom=as.character(seqnames(lifted)),
             start=start(lifted)-1L,end=end(lifted),strand=as.character(strand(lifted)),
             back_start=start(returned)-1L,back_end=end(returned))
}
bed <- convert(1L)
closed <- convert(0L)
stopifnot(all(bed$chrom==closed$chrom),all(bed$start==closed$start+1L),
          all(bed$end==closed$end),all(bed$strand=="+"))
fwrite(rbind(bed,closed),file.path(out,"ramirez_both_starts.tsv"),sep="\t")
intervals <- cbind(region_mm9,bed[,.(chrom,start,end)])

# 29z01.3  Keep the one-to-many assignment and recalculate the nominal tail ----
# A developmental correlation across 12 ages has 10 residual degrees
# of freedom. Compare the published P to this two-sided tail before
# applying the observed positive-correlation and nominal P rule.
pairs <- merge(intervals,targets[,.(TE,target,r,p)],by="TE",all.x=TRUE,allow.cartesian=TRUE)
unassigned <- pairs[is.na(target)]
print(unassigned)
pairs[,nominal:=r>0 & p<.05]
ages <- names(fread(paths[3],nrows=0))[-(1:4)]
df <- length(ages)-2L
stopifnot(df==10L)
tails <- pairs[,.(TE,target,r,p,nominal)]
tails[,t:=abs(r)*sqrt(df/(1-r*r))]
tails[,calculated_p:=2*stats::pt(-t,df=df)]
tails[,alternative_eight:=2*stats::pt(-abs(r)*sqrt(6/(1-r*r)),df=6)]
print(tails[,.(n=sum(is.finite(p)),max_error=max(abs(calculated_p-p),na.rm=TRUE),
               max_eight_error=max(abs(alternative_eight-p),na.rm=TRUE))])
zic <- pairs[target %in% c("Zic1","Zic4")]
print(zic[,.(n=.N,nominal=sum(nominal)),by=target])
print(zic[TE=="chr9:90587922-90588212"])
write_precise(pairs,file.path(out,"ramirez_zic.tsv"))
write_precise(tails,file.path(out,"ramirez_pearson.tsv"))
cat("Saved developmental enhancer coordinates and target assignments in",out,"\n")
