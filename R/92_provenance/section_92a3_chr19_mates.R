# 92_provenance/section_92a3_chr19_mates.R
# How many proper pairs does a positive TLEN filter on read 1 retain?
# Unit is a chr19 alignment by mate, library and template-length sign.
# Inputs are the 32 indexed BAMs in 92a and mm10 lengths from 04a.
# Outputs in 92_provenance/tables are chr19_records.tsv, chr19_halves.tsv
# and chr19_retained.tsv.
# Working directory is research/R
# Rscript 92_provenance/section_92a3_chr19_mates.R

suppressPackageStartupMessages({
  library(Rsamtools)
  library(data.table)
})
source("shared/precision.R")
setDTthreads(1L)
tables <- "92_provenance/tables"
files <- fread(file.path(tables,"templates/sources.tsv"))
genome <- fread("04_reference/tables/sequence.tsv")
chromosome <- "chr19"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
examples <- c("H3K27acEarlyCtrl1","RING1B_260810_2_mut")
end <- genome[chrom==chromosome,length]
region <- GRanges(chromosome,IRanges(1L,end))

# 1. Decode both mates in the indexed region. The historical flag 66
# requires proper pairing (bit 2) and read 1 (bit 64). The separate
# full-pair rule accepts either mate, excludes secondary and supplementary
# records and requires a positive signed TLEN. Count the rules independently.
read_mates <- function(i) {
  file <- files$path[i]
  record <- scanBam(file,param=ScanBamParam(which=region,
                    what=c("flag","isize","mapq","pos","mpos")))[[1]]
  proper <- bitwAnd(record$flag,2L)!=0
  first <- bitwAnd(record$flag,64L)!=0
  primary <- bitwAnd(record$flag,0x900L)==0
  positive <- record$isize>0
  keep <- proper & first
  old <- keep & positive
  one_per_pair <- proper & primary & positive
  sizes <- data.table(library=files$opus[i],bam=file,A_f66_tlenpos=sum(old),
          B_f66_all=sum(keep),C_pairs_any_tlenpos=sum(one_per_pair),
          S_f66_secsupp=sum(keep & !primary),zero=sum(keep & record$isize==0))
  # Use the same boundaries as the two original template diagnostics.
  # A length of exactly 250 belongs to the middle category in this test.
  observed <- data.table(span=abs(record$isize[keep]),isize=record$isize[keep],
          quality=record$mapq[keep],equal=record$pos[keep]==record$mpos[keep])
  halves <- observed[,.(library=files$opus[i],n=.N,meanspan=mean(span),
         eqpos=sum(equal),diffpos=sum(!equal),lt120=sum(span<120),
         length120to250=sum(span>=120 & span<=250),gt250=sum(span>250),
         q30=sum(quality>=30),qlt30=sum(quality<30)),
         by=.(direction=fcase(isize>0,"pos",isize<0,"neg",default="zero"))]
  cat(sizes$library,sizes$A_f66_tlenpos,"of",sizes$C_pairs_any_tlenpos,"positive read-1 records\n")
  list(sizes=sizes,halves=halves)
}
example <- which(files$opus==examples[1])
first <- read_mates(example)
print(first$halves)

# 2. Compare actual denominators instead of assuming that the two
# single-record rules agree. Preserve a secondary-record diagnostic.
ids <- setdiff(seq_len(nrow(files)),example)
results <- parallel::mclapply(ids,read_mates,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(results,is.list,TRUE))
if(length(failed)) stop(files$path[ids[failed[1]]]," ",results[[failed[1]]])
results <- c(list(first),results)
totals <- rbindlist(lapply(results,"[[","sizes"))
totals[,A_over_C:=A_f66_tlenpos/C_pairs_any_tlenpos]
totals[,B_minus_C:=B_f66_all-C_pairs_any_tlenpos]
print(totals[,.(libraries=.N,min_retained=min(A_over_C),max_retained=max(A_over_C),
                nonprimary=sum(S_f66_secsupp),different=sum(B_minus_C!=0))])
write_precise(totals,file.path(tables,"chr19_records.tsv"))

# 3. The proportion discarded can be near one half even when a
# particular feature is preferentially lost. Inspect span and quality
# directly. Each denominator is the relevant TLEN sign group.
measurements <- rbindlist(lapply(results,"[[","halves"))
fields <- c("lt120","length120to250","gt250","q30","eqpos")
long <- melt(measurements,id.vars=c("library","direction","n"),measure.vars=fields,
             variable.name="quantity",variable.factor=FALSE)
long[,percent:=100*value/n]
profiles <- dcast(long,library+quantity~direction,value.var="percent")
profiles[,positive_minus_negative:=pos-neg]
print(profiles[library %in% examples])
write_precise(measurements,file.path(tables,"chr19_halves.tsv"))
write_precise(profiles,file.path(tables,"chr19_retained.tsv"))
cat("Saved independent mate and sign counts in",tables,"\n")
