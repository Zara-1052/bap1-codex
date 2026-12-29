# 54_biochemical_review/section_54b02_coordinate_check.R
# Does a one-base shift explain the calls at non-CpG positions?
# Unit    One chromosome 1 observation in the first WGBS 6 h and ACE 12 h libraries.
# Inputs  The 54b01 endpoint manifest, two retained Bismark files and the indexed mm10 FASTA.
# Outputs tables/coordinate_shifts.tsv, non_cg_calls.tsv, call_labels.tsv and triplets.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b02_coordinate_check.R

source("54_enzyme_controls/enzyme_inputs.R")
source("69_strand_index/converted_words.R")
tables <- "54_biochemical_review/tables"
manifest <- read.delim(file.path(tables,"endpoints.tsv"))
fasta <- file.path(control_work,"reference_data/mm10_full/mm10.fa")
samples <- c("GSM4822609","GSM5963874")
data.table::setDTthreads(1L)

# 1. The first count attempt stopped because some reported CpGs
# failed a sequence check. Compare the published coordinates with
# both alternatives, retaining repeated calls at a position.
stopifnot(sha(fasta)=="77b2ba3a7d3e35dd1f3d01332c3994f36744ffef8ce285bda0f4a11b5972b70d")
chr1 <- read_mm10_bytes(fasta,"chr1")
read_chr1 <- function(gsm) {
  library <- manifest[which(manifest$gsm==gsm),]
  path <- file.path(source_data,"geo",library$name)
  stopifnot(nrow(library)==1L, sha(path)==library$sha256)
  calls <- data.table::fread(path,skip=1,sep="\t",header=FALSE,select=2:5,
           colClasses=list(character=c(2L,3L,5L),integer=4L),data.table=FALSE)
  names(calls) <- c("flag","chrom","position","call")
  calls$file_row <- seq_len(nrow(calls)) + 1L
  calls$gsm <- gsm
  subset(calls,chrom=="1")
}
wgbs <- read_chr1(samples[1])
ace <- read_chr1(samples[2])
calls <- rbind(wgbs,ace)
stopifnot(all(calls$position>4L & calls$position<=length(chr1)-4L),
          all((calls$flag=="+")==(calls$call=="Z")))

# The deposited base is one-based and so is an R index. Either C or
# G can identify a CpG. The flag alone cannot tell us which one.
is_cg <- function(p) {
  c <- charToRaw("C")
  g <- charToRaw("G")
  (chr1[p]==c & chr1[p+1L]==g) | (chr1[p-1L]==c & chr1[p]==g)
}
calls$published <- is_cg(calls$position)
calls$one_before <- is_cg(calls$position-1L)
calls$one_after <- is_cg(calls$position+1L)
shift_counts <- do.call(rbind,lapply(samples,function(lib) {
  d <- calls[calls$gsm==lib,]
  n <- colSums(d[c("one_before","published","one_after")])
  data.frame(gsm=lib,shift=-1:1,cg=n,non_cg=nrow(d)-n,fraction_cg=n/nrow(d))
}))
print(shift_counts,row.names=FALSE)

# 2. Are the unexplained calls mostly protected? Which reference
# base and flanks recur? Keep the original row for each exclusion.
miss <- subset(calls,!published)
miss$window <- vapply(miss$position,function(p) rawToChar(chr1[(p-4L):(p+4L)]),"")
miss$base <- substr(miss$window,5L,5L)
miss$triplet <- substr(miss$window,4L,6L)
print(head(miss[miss$gsm==samples[1],c("gsm","file_row","position","window","call")],10L))
labels <- aggregate(list(n=miss$position),miss[c("gsm","call","base")],length)
print(labels)
# Break equal frequencies by first observation in the file.
triplets <- do.call(rbind,lapply(samples,function(lib) {
  d <- miss$triplet[miss$gsm==lib]
  words <- unique(d)
  n <- tabulate(match(d,words),length(words))
  rank <- order(-n,seq_along(n))
  data.frame(gsm=lib,rank=seq_along(rank),triplet=words[rank],n=n[rank])
}))
write_precise(shift_counts,file.path(tables,"coordinate_shifts.tsv"))
write_precise(miss,file.path(tables,"non_cg_calls.tsv"))
write_precise(labels,file.path(tables,"call_labels.tsv"))
write_precise(triplets,file.path(tables,"triplets.tsv"))
cat("Saved",nrow(miss),"excluded calls in",tables,
    "\nThese two checks alone cannot identify the source of a discrepant base.\n")
