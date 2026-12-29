# From research/R   Rscript verification/rna/check_67l2.R
source("verification/rna/snp_checks.R")
data.table::setDTthreads(1L)
d <- read67("ring_dosage.tsv")
x <- data.table::fread(file.path(reference67,"windows.tsv.gz"),data.table=FALSE)
k <- read67("k6/window_calls.tsv.gz",review67)
g <- read67("genome_window_calls.tsv.gz",review67)
y <- subset(x,chrom=="chr8" & lib %in% d$lib & mb %in% d$mb)
keys <- c("lib","mb")
fields <- function(x) subset(x,chrom=="chr8" & lib %in% d$lib & mb %in% d$mb)
target <- expand.grid(lib=unique(d$lib),mb=49:71,stringsAsFactors=FALSE)
target <- merge(target,y[c(keys,"shared_site_reads","dose")],by=keys,all.x=TRUE)
target$dose[target$shared_site_reads<10] <- NA_integer_
observed <- d[c(keys,"dose")]
tests <- list(states=compare_sheet(observed,target[c(keys,"dose")],"qualified dosage",key=keys,atol=0,rtol=0))
for (label in c("regional","genomic")) {
  ref <- fields(if (label=="regional") k else g)
  selected <- merge(expand.grid(lib=unique(d$lib),mb=49:71),ref[c(keys,"call")],by=keys,all.x=TRUE)
  names(selected)[3] <- "decision"
  tests[[label]] <- compare_sheet(d[c(keys,"decision")],selected,label,key=keys)
}
exceptions <- read67("ring_exceptions.tsv")
stopifnot(nrow(exceptions)==6L,all(exceptions$decision=="carrier"),all(exceptions$dose==1L),
          identical(sort(unique(exceptions$mb)),62:63))
lines <- readLines(file.path(reference67,"readme_stats.txt"))
for (library in unique(exceptions$lib)) {
  row <- grep(paste0(library," chr8 dose"),lines,value=TRUE)
  entries <- unlist(strsplit(sub(".* dose: ","",row)," "))
  m <- subset(y,lib==library & shared_site_reads>=10)
  m <- m[order(m$mb),]
  stopifnot(identical(grep("^(49|5[0-9]|6[0-9]|7[01]):",entries,value=TRUE),
                      paste(m$mb,m$dose,sep=":")))
}
linkage <- read67("ring_genotype_linkage.tsv")
original <- subset(read67("cohort_dose_differences.tsv.gz",reference67),chrom=="chr8" & assay=="RING1B" & mb %in% d$mb)
joined <- subset(linkage,cohort=="all" & measured_mut>0L & measured_ctrl>0L)
expected <- with(original,data.frame(mb,measured_mut=n_mut,carrier_mut=mut_carriers,
                                      measured_ctrl=n_ctrl,carrier_ctrl=ctrl_carriers))
tests$ring <- compare_sheet(joined[names(expected)],expected,"all RING1B",key="mb")
full <- subset(read67("window_genotype_tests.tsv.gz",reference67),chrom=="chr8" & mb %in% d$mb)
stats <- with(full,data.frame(mb,animal_mut=mut_carriers,tested_mut=n_mut,animal_ctrl=ctrl_carriers,
                               tested_ctrl=n_ctrl,fisher_p=p_carrier,adjusted_p=p_carrier_fwer_perm))
tests$animals <- compare_sheet(display67(subset(linkage,cohort=="August" & !is.na(tested_mut))[names(stats)]),
                               stats,"all animals",key="mb",atol=0,rtol=0,hits="adjusted_p")
# Check overlap with laboratory results directly, separately from the
# fitted result used in 67l2. Also query the independent chapter 45 union.
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep"
archive <- data.table::fread(file.path(lab,"260929_adult_Ring1B_3rep_diffbind_results.txt"),data.table=FALSE)
tiles <- as.data.frame(readRDS("45_acquisition/tables/windows.rds"))
ranges <- GenomicRanges::GRanges("chr8",IRanges::IRanges(c(62000001L,63000001L),width=1000000L))
peaks <- with(archive,GenomicRanges::GRanges(seqnames,IRanges::IRanges(start,end)))
dna <- with(tiles,GenomicRanges::GRanges(chrom,IRanges::IRanges(start-249L,width=1000L)))
n <- function(x) GenomicRanges::countOverlaps(ranges,x,ignore.strand=TRUE)
feature <- data.frame(chrom="chr8",mb=62:63,lab_sites=n(peaks),lab_significant=n(peaks[archive$FDR<.05]),
                      dna_screen=n(dna),dna_selected=n(dna[tiles$flag_ring]))
tests$effect <- compare_sheet(read67("ring_feature_overlap.tsv"),feature,"lab intervals and DNA inputs")
print(linkage[linkage$mb %in% c(61,62,63,64),])
print(feature)
write_checks(do.call(rbind,tests),"verification/rna/67l2.tsv")
