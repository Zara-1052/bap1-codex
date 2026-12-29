# 54_tissue/section_54o_mouse_context.R
# Does a genomic strand comparison vary by the surrounding eight bases?
# Unit: a mouse CpG with both strands measured in a single run.
# Inputs: the 54l event sources, 53e grid and 53f assembly comparison.
# Outputs: 54_tissue/review/{mouse.tsv.gz,mouse_support.tsv}
# Working directory: research/R
# Rscript 54_tissue/section_54o_mouse_context.R

suppressPackageStartupMessages(library(data.table))
source("69_strand_index/strand_events.R")
source("shared/precision.R")
source("shared/geo_records.R")
source("53_sequence/word_grid.R")
root <- "54_tissue/review"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
files <- read.delim("54_tissue/tables/strand_sources_all.tsv")
events <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence/em_genome")
auto <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
setDTthreads(1L)
stopifnot(nrow(files)==16L*19L,all(files$spots==8000000),!anyDuplicated(files[c("chrom","run")]))

# 1. Begin with all alignments. Sorting a coordinate key lets us
# choose one fragment per pair of endpoints before considering the call.
# Keep the first copy in file order and require a mapped second end.
strand_rates <- function(e) {
  paired <- as.data.table(e[e$insert>0, ])
  key <- c("position","strand","mate","offset","insert")
  unique_pairs <- unique(paired,by=key)
  setorder(unique_pairs,position,strand,mate,offset,insert)
  rates <- unique_pairs[,.(m=sum(retained),n=.N),by=.(position,strand,mate)]
  rates[,percent:=100*m/n]
  # R1 precedes R2 for each strand, even when R2 had more reads.
  first <- unique(rates,by=c("position","strand"))
  plus <- first[strand==0L]
  minus <- first[strand==1L]
  dyads <- merge(plus,minus,by="position",suffixes=c("_plus","_minus"))
  list(dyads=dyads,paired=nrow(paired),distinct=nrow(unique_pairs),strands=nrow(first))
}
example <- decode_events(file.path(events,"SRR16892995/chr19.ev"))
example_rates <- strand_rates(example)
print(head(example_rates$dyads))
print(example[example$position==example_rates$dyads$position[1], ])

# 2. Use the same flank checks as the primary comparison, but
# group the actual strand measurements directly by their 8-mers.
# A dyad with multiple reads has the same weight as one covered once.
by_chromosome <- function(chr) {
  grid <- read_words(chr)
  same <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))
  allowed <- same & grid$codes>=0L & grid$shifted>=0L
  libraries <- files[files$chrom==chr, ]
  measurements <- support <- list()
  for (j in seq_len(nrow(libraries))) {
    run <- libraries$run[j]
    path <- file.path(events,run,paste0(chr,".ev"))
    stopifnot(file_sha(path)==libraries$sha256[j])
    e <- decode_events(path)
    x <- strand_rates(e)
    table <- x$dyads
    i <- match(table$position,grid$pos)
    valid <- !is.na(i) & allowed[i]
    paired <- table[valid]
    paired[,context_id:=grid$codes[i[valid]]]
    sums <- paired[,.(n=.N,plus=sum(percent_plus),minus=sum(percent_minus)),by=context_id]
    setorder(sums,context_id)
    measurements[[j]] <- data.frame(chrom=chr,run,sums)
    support[[j]] <- data.frame(chrom=chr,run,events=nrow(e),paired=x$paired,distinct=x$distinct,
           strands=x$strands,dyads=nrow(table),on_grid=sum(!is.na(i)),eligible=sum(valid),words=nrow(sums))
  }
  cat(chr,"retained dyads",sum(rbindlist(support)$eligible),"\n")
  list(measured=rbindlist(measurements),counts=rbindlist(support))
}
results <- parallel::mclapply(auto,by_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",results[[bad[1]]])
mouse <- rbindlist(lapply(results,"[[","measured"))
support <- rbindlist(lapply(results,"[[","counts"))
stopifnot(!anyDuplicated(mouse,by=c("chrom","run","context_id")),sum(mouse$n)==sum(support$eligible))
write_precise(mouse,file.path(root,"mouse.tsv.gz"))
write_precise(support,file.path(root,"mouse_support.tsv"))
cat(nrow(mouse),"chromosome, library and word totals in",root,"\n")
