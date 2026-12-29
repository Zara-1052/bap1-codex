source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/parmar_method/results"
out <- "29_parmar_method/tables"
verify <- file.path(dirname(reference),"verify/results")
# Check sample order, BED membership, slot multiplicity, and every
# raw region measurement. Coordinate duplicates retain BED order.
versions <- new("bed_versions.tsv")
stopifnot(identical(versions$md5,c("8ad533bed004ab0e9505836d78b01b9d","4a6c5b2a1f1fa5daeade94805def9b15")))
for (panel in c("pilot","validation")) {
  path <- if (panel=="pilot") "timing_test_50regions.bed" else "validation_regions.bed"
  equal <- identical(readLines(file.path(out,paste0(panel,".bed"))),readLines(file.path(reference,path)))
  cat(panel,"ordered BED records identical",equal,"\n")
  stopifnot(equal)
}
sample <- new("libraries.tsv",chars="date")
sex <- fread(file.path(dirname(reference),"logs/sex_balance.log"))
m <- sex[match(paste0("H2AK119ubLate",sample$lib),public_name)]
stopifnot(identical(sample$age,m$age),identical(sample$sex,m$sex),
          identical(sample$date,as.character(m$collection_date)))
fragments <- new("fragment_totals.tsv")
compare_tables("29pm04_totals",fragments,record(verify,"fragment_totals.tsv"),"lib")
total <- new("track_totals.tsv")[source=="percentile",.(track=paste0("H2AK119ub",lib),
        T_chr1_19_all=T_all,T_chr1_19_readable=T_readable,p99_nonzero_masked=p99_nonzero)]
# Up to the last few binary digits from summing 50 million values.
compare_tables("29pm03_totals",total,record(verify,"track_totals.tsv"),"track",names(total)[-1],1e-12,1e-13)
keys <- c("chrom","start","end")
for (panel in c("me3late","pcgenes")) {
  for (kind in c("fragment_counts","region_means","parmar_sums")) {
    name <- paste0(panel,"_",kind,".tsv.gz")
    x <- new(name)
    y <- record(if (kind=="parmar_sums") reference else verify,name)
    x[,index:=.I]
    y[,index:=.I]
    # R sums exact 50 bp base contributions locally. Python used
    # cumsum over expanded bases. Require 2e-10 absolute plus 1e-12
    # relative for 2,000-bin sums and integral means. Zeroes are exact.
    continuous <- if (kind=="fragment_counts") character() else setdiff(names(y),c(keys,"index"))
    compare_tables(paste0("29pm_",panel,"_",kind),x,y,c(keys,"index"),continuous,2e-10,1e-12,
        thresholds=setNames(rep(list(0),length(continuous)),continuous))
  }
}
elig <- new("eligibility.tsv.gz")
chunks <- elig[,.(input=.N,kept=sum(keep)),by=.(set,chunk)][order(set,chunk)]
print(chunks)
stopifnot(identical(chunks$input,c(3953L,3953L,3953L,3950L,5650L,5650L,5650L,5647L)),
     identical(chunks$kept,c(3953L,3953L,3953L,3950L,5649L,5650L,5650L,4044L)))
# Compare both deepTools serialization formats with the R partition.
# The unrounded sum can differ from the compressed matrix by at
# most 2,000 * 0.5e-6. Printed-format sums use 1e-9 addition error.
actual <- new("two_formats.tsv.gz")
signal <- readRDS(file.path(out,"measurements.rds"))
idx <- elig[actual,on=keys,which=TRUE]
library_index <- match(actual$lib,sample$lib)
stopifnot(!anyNA(idx),length(idx)==nrow(actual),!anyNA(library_index))
precise <- signal$precise[cbind(idx,library_index)]
one_more <- function(field) {
   added <- rep(0,length(idx))
   keep <- library_index<nrow(sample)
   added[keep] <- signal[[field]][cbind(idx[keep],library_index[keep]+1L)]
   added
}
expected <- copy(actual)
expected[,correct:=signal$mat[cbind(idx,library_index)]]
expected[,first_next:=one_more("mat_first")]
expected[,overlapping:=correct+first_next]
expected[,tab:=signal$tab[cbind(idx,library_index)]]
expected[,tab_lab:=tab+one_more("left")]
fields <- c("correct","first_next","overlapping","tab","tab_lab")
by_panel <- c("panel",keys,"lib")
compare_tables("29pm02_05_rounded",expected[,c(by_panel,fields),with=FALSE],
           actual[,c(by_panel,fields),with=FALSE],by_panel,fields,1e-9,1e-14)
actual[,absolute:=abs(precise-correct)]
actual[,rel:=absolute/pmax(precise,1e-12)]
actual[,old_overlap:=(overlapping-correct)/pmax(correct,1e-12)]
print(actual[,.(max_abs=max(absolute),max_relative=max(rel),median_relative=median(rel),
   overlap_median=median(old_overlap),overlap_max=max(old_overlap)),by=panel])
stopifnot(max(actual$absolute)<.001000001,
  signif(actual[panel=="validation",max(rel)],8)==5.8761798e-8,
  signif(actual[panel=="pilot",max(rel)],3)==2.46e-8,
  signif(actual[panel=="validation",max(old_overlap)],3)==8.80e11)
write_precise(actual,"verification/chromatin/fields/29pm02_05_partition.tsv.gz")
# Independent exact mean and summed bins with no coordinate duplicates.
width <- new("width_contrast.tsv")[duplicates==FALSE]
stopifnot(all(width$rows==c(15809,20990)),all(width$positive==c(189699,250650)),
  all(signif(width$median,3)==c(-8.33e-7,-2.39e-7)),all(round(width$within_01,4)==c(1,.9996)),
  all(signif(width$median_sd,3)==c(3.10e-4,2.63e-4)),
  all(signif(width$p99_sd,4)==c(8.611e-4,2.414e-3)))
cat("Both historical width diagnostics, all panels and exclusions verified\n")
