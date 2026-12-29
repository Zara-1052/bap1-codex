# 29_coding/section_29c02_refseq_members.R
# Are all intervals in the reported H3K27me1 analysis protein-coding genes?
# Unit    One merged interval, with or without a v2 DiffBind report row.
# Inputs  29c01 curated RefSeq spans and second release, independently checked with BEDTools.
# Outputs 29_coding/tables/h3k27me1_intervals.tsv.gz and membership audit.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c02_refseq_members.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_coding/tables"
inputs <- readRDS(file.path(out,"refseq_candidates.rds"))
sources <- fread(file.path(out,"h3k27me1_sources.tsv"))
bedtools <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/mariner_env/bin/bedtools")
curated <- inputs$transcripts
unions <- inputs$unions
report <- inputs$report

# 29c02.1  Check the coding implication of the transcript prefix ----
# Two additional BED columns delimit the translated portion. A zero
# width identifies an NR transcript. Report unions containing only
# such records separately even when the laboratory fit was significant.
raw <- fread(sources[label=="curated",path],header=FALSE,select=c(4,7,8),
             col.names=c("transcript","cds_start","cds_end"))
stopifnot(identical(curated$transcript,raw$transcript),all(curated$start<=raw$cds_start),
          all(raw$cds_end<=curated$end),
          all((raw$cds_start==raw$cds_end)==(curated$prefix=="NR")))
print(table(curated$prefix,raw$cds_start==raw$cds_end))

# 29c02.2  Independently merge the BED starts and ends ----
# For each overlap of at least one base count all records, then
# count those with a coding segment. Compare in genomic order.
file <- tempfile(fileext=".bed")
bed <- curated[,.(chrom,start,end,coding=as.integer(prefix!="NR"))]
setorderv(bed,coordinates)
fwrite(bed,file,sep="\t",col.names=FALSE)
print(system2(bedtools,"--version",stdout=TRUE))
cmd <- paste(shQuote(bedtools),"merge -i",shQuote(file),"-d -1 -c 4,4 -o count,sum")
cat(cmd,"\n")
check <- fread(cmd=cmd,header=FALSE,col.names=c(coordinates,"num","coding"))
stopifnot(nrow(check)==nrow(unions),all(check$num==unions$n_tx),
          all(check$coding==unions$NM+unions$NP),
          all(check$chrom==unions$chrom & check$start==unions$start & check$end==unions$end))

# 29c02.3  Restore intervals absent from the report ----
# An unreported interval has no estimated sign. It contributes to
# the untested denominator but to neither directional count.
report[,dpa_rank:=.I]
missing <- report[!unions,on=coordinates]
if (nrow(missing)) {
  print(head(missing))
  stop("Unmatched v2 interval")
}
joined <- merge(unions,report,by=coordinates,all.x=TRUE,sort=FALSE)
joined[,tested:=!is.na(dpa_rank)]
joined[tested==FALSE,c("up","down"):=FALSE]
joined[,coding_member:=!nr_only]
joined[,nr_only_test:=nr_only & tested]
print(joined[tested==TRUE & chrom!="chrM",.(n=.N,gain=sum(up),loss=sum(down)),by=nr_only])
print(head(joined[down==TRUE & nr_only==TRUE,.(chrom,start,end,Fold,FDR,members)]))
write_precise(joined,file.path(out,"h3k27me1_intervals.tsv.gz"))
write_precise(joined[tested==FALSE],file.path(out,"untested_unions.tsv.gz"))
cat("Saved",nrow(joined),"merged intervals, including",sum(!joined$tested),"without estimates in",out,"\n")
