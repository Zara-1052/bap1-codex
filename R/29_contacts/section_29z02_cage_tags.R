# 29_contacts/section_29z02_cage_tags.R
# Which strand and position initiate transcription near the overlapping Zic promoters?
# Unit    a one-base CAGE position with its multiplicity, separately in each library
# Inputs  29p02 locus genes and seven original FANTOM5 cerebellum SGA files in mm10
# Outputs 29_contacts/tables/ cage_sources.tsv, cage_tags.tsv.gz and zic_cage.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z02_cage_tags.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_contacts/tables"
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/cage")
source_url <- "https://epd.expasy.org/mga/mm10/fantom5/fantom5.html"
chr9 <- "NC_000075.6"
limits <- c(90200000L,92100000L)
targets <- c("Zic1","Zic4","Gm29478","Gm28703","Gm28652","Gm31409","A730094K22Rik")
radii <- c(100L,500L,2000L)

# 29z02.1  Identify the age and library from the deposited source list ----
# There is only one day-30 library. Preserve all individual libraries
# before averaging their per-million tag counts by age.
index <- readLines(file.path(folder,"fantom5.html"),warn=FALSE)
links <- unlist(regmatches(index,gregexpr("href='[^']+'",index)))
urls <- sub("^href='(.*)'$","\\1",links)
selected <- grep("cerebellum_cNeonateN(06|09|30)",urls,value=TRUE)
urls <- xml2::url_absolute(selected,source_url)
file_name <- basename(urls)
accession <- sub("^.*(CNhs[0-9]+).*$","\\1",file_name)
day <- as.integer(sub("^.*NeonateN([0-9]+).*$","\\1",file_name))
paths <- file.path(folder,file_name)
libraries <- data.table(Tag=accession,age=day,url=urls,bytes=file.size(paths),
                        sha256=vapply(paths,digest::digest,"",algo="sha256",file=TRUE))
print(libraries[,.(Tag,age,bytes)])
stopifnot(!anyNA(day),!anyDuplicated(accession),!anyNA(libraries$bytes))

# 29z02.2  Stream one complete library to count the normalization denominator ----
# A row with six reads is six tags. The SGA position is one-based
# and the lab coordinates are zero-based. Keep the strand as given.
locus_tags <- function(path) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  total <- chromosome <- processed <- 0
  chunks <- list()
  repeat {
    lines <- readLines(stream,n=250000L,warn=FALSE)
    if (!length(lines)) break
    tags <- fread(text=paste0(paste(lines,collapse="\n"),"\n"),header=FALSE,sep="\t",
                  col.names=c("accession","feature","position","strand","reads"),
                  colClasses=c("character","character","integer","character","integer"))
    stopifnot(nrow(tags)==length(lines),all(tags$feature=="CAGE"),all(tags$strand %in% c("+","-")),
              all(tags$reads>=0L))
    processed <- processed+nrow(tags)
    total <- total+sum(tags$reads)
    tags9 <- tags[accession==chr9]
    chromosome <- chromosome+sum(tags9$reads)
    tags9[,start:=position-1L]
    local <- tags9[start>=limits[1] & start<limits[2],.(start,strand,reads)]
    if (nrow(local)) chunks[[length(chunks)+1L]] <- local
  }
  region <- rbindlist(chunks)
  stopifnot(total>chromosome,chromosome>=nrow(region),nrow(region)>0,all(region$reads>0L))
  cat(sprintf("Read %d SGA rows, %d total tags, %d on chromosome 9 and %d in the locus\n",
              processed,total,chromosome,sum(region$reads)))
  list(region=region,counts=data.table(total=total,chr9=chromosome,n_local=sum(region$reads)))
}
first <- locus_tags(paths[1])
print(head(first$region))
all_libraries <- c(list(first),lapply(paths[-1],locus_tags))
sources <- cbind(libraries,rbindlist(lapply(all_libraries,function(x)x$counts)))
local <- rbindlist(setNames(lapply(all_libraries,function(x)x$region),accession),idcol="Tag")
fwrite(sources,file.path(out,"cage_sources.tsv"),sep="\t")
fwrite(local,file.path(out,"cage_tags.tsv.gz"),sep="\t")

# 29z02.3  Sum both strands at each TSS and locate the strongest sense position ----
# Count each position within the inclusive radius. Work one gene at
# a time, so one tag can contribute to several nearby ranges. With
# tied peak counts use the lower genomic position.
genes <- fread(file.path(out,"zic_region_genes.tsv"),na.strings="NA")[name %in% targets]
stopifnot(setequal(genes$name,targets),!anyDuplicated(genes$name))
tss_counts <- function(tags,gene,radius_bp,total) {
  around <- tags[abs(start-gene$tss)<=radius_bp]
  same <- around[strand==gene$strand]
  counts <- same[,.(n=sum(reads)),by=start][order(start)]
  sense <- sum(counts$n)
  other <- sum(around$reads)-sense
  best <- if (sense>0) counts$start[which.max(counts$n)] else NA_integer_
  data.table(gene=gene$name,tss=gene$tss,radius=radius_bp,strand=gene$strand,
             sense,other,sense_tpm=sense/total*1e6,other_tpm=other/total*1e6,
             peak=best,n_peak=if (sense>0) max(counts$n) else 0L)
}
zic1 <- tss_counts(first$region,genes[name=="Zic1"],500L,first$counts$total)
print(zic1)
profiles <- list()
for (i in seq_len(nrow(sources))) {
  library_tags <- local[Tag==sources$Tag[i]]
  stopifnot(sum(library_tags$reads)==sources$n_local[i])
  results <- list()
  for (j in seq_len(nrow(genes))) for (radius in radii) {
    results[[length(results)+1L]] <- tss_counts(library_tags,genes[j],radius,sources$total[i])
  }
  profiles[[i]] <- cbind(tag=sources$Tag[i],days=sources$age[i],rbindlist(results))
}
counts <- rbindlist(profiles)
by_age <- counts[radius==500L,lapply(.SD,mean),by=.(gene,days),.SDcols=c("sense","other","sense_tpm","other_tpm")]
print(by_age[order(gene,days)])
write_precise(by_age,file.path(out,"cage_by_age.tsv"))
write_precise(counts,file.path(out,"zic_cage.tsv"))
cat("Saved individual CAGE tags, libraries and initiation profiles in",out,"\n")
