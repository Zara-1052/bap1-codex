# 63_chromatin_identity/section_63v_locus_scan.R
# Do 500 bp windows indicate a different set of deleted exons in RING1B?
# Unit    One nonoverlapping 500 bp window across 40 kb of mm10 chr14.
# Inputs  63s H2AK119ub fragment counts, 63t RING1B BAMs and Bap1-201 exons in GENCODE vM25.
# Outputs 63_chromatin_identity/initial/{locus_counts,locus_effects,locus_collapsed,locus_exons}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63v_locus_scan.R

source("shared/precision.R")
source("63_chromatin_identity/bap1_fragments.R")
out <- "63_chromatin_identity/initial"
bams <- read.delim("63_chromatin_identity/tables/libraries.tsv")
dedup <- read.delim(file.path(out,"ring1b_dedup_counts.tsv"))
ub <- read.delim(file.path(out,"ub_scan.tsv"))
gtf <- Sys.getenv("BAP1_GTF25","/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
begin <- 31236000L
end <- 31276000L
width <- 500L
data.table::setDTthreads(1L)

# 1. Recover the coordinates underlying the manually listed exons.
# Compare the historical inclusive test to an explicit half-open test.
exon_table <- function(path) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  found <- character()
  repeat {
    lines <- readLines(stream,n=100000L)
    if (!length(lines)) break
    hits <- grep('^chr14\t[^\t]+\texon\t.*transcript_id "ENSMUST00000022458[.]',lines,value=TRUE)
    found <- c(found,hits)
  }
  x <- t(vapply(strsplit(found,"\t",fixed=TRUE),function(z) z[c(4,5,7)],character(3)))
  stopifnot(nrow(x)==17L,all(x[,3]=="+"))
  data.frame(exon=seq_len(nrow(x)),first=as.integer(x[,1]),last=as.integer(x[,2]))
}
exons <- exon_table(gtf)
stopifnot(!is.unsorted(exons$first),exons$first[6]-1L==31254032L,exons$last[12]==31256791L)
write_precise(exons,file.path(out,"locus_exons.tsv"))
windows <- data.frame(start=seq(begin,end-width,width))
historical <- vapply(windows$start,function(position)
  paste(exons$exon[exons$first<=position+width & exons$last>=position],collapse=","),"")
corrected <- vapply(windows$start,function(position)
  paste(exons$exon[exons$first-1L<position+width & exons$last>position],collapse=","),"")
cat(sum(historical!=corrected),"exon labels change at exact boundaries\n")

# 2. The earliest scan used starts of reads for RING1B but midpoints
# of fragments for H2AK119ub. Keep a distinct-endpoint reanalysis
# beside it. Group repeated reads before assigning a midpoint.
bin_counts <- function(x) {
  in_scope <- x>=begin & x<end
  tabulate((x[in_scope]-begin)%/%width+1L,nbins=nrow(windows))
}
raw <- unique_pairs <- windows
for (i in seq_len(nrow(dedup))) {
  id <- paste0(substr(dedup$genotype[i],1,1),sub("p","",dedup$pair[i]))
  path <- bams$path[basename(bams$path)==dedup$bam[i]]
  stopifnot(length(path)==1L)
  x <- scan_interval(path,"chr14",begin-2000L,end+2000L,c("pos","mpos","flag","mapq","isize"))
  raw[[id]] <- bin_counts(x$pos[usable_read(x)]-1L)
  span <- abs(x$isize)
  eligible <- which(usable_read(x) & bitwAnd(x$flag,66L)==66L & span>=1L & span<=2000L)
  templates <- unique(data.frame(left=pmin(x$pos[eligible],x$mpos[eligible])-1L,span=span[eligible]))
  unique_pairs[[id]] <- bin_counts(templates$left+templates$span%/%2L)
}
for (condition in c("Ctrl","Mut")) {
  id <- paste0("ub_",tolower(condition))
  within <- ub[grepl(condition,ub$library),]
  combine <- function(policy) {
    totals <- aggregate(n~start,within[within$version==policy,],sum)
    stopifnot(identical(as.numeric(totals$start),as.numeric(windows$start)))
    totals$n
  }
  raw[[id]] <- combine("historical")
  unique_pairs[[id]] <- combine("collapsed")
}
raw$exons <- ifelse(nzchar(historical),historical,NA_character_)
unique_pairs$exons <- ifelse(nzchar(corrected),corrected,NA_character_)
write_precise(raw,file.path(out,"locus_counts.tsv"))

# 3. Normalize the mutant-to-control ratio by the corresponding
# outer-window total. The half count stabilizes each individual bin.
locus_effects <- function(d) {
  outer <- d$start<31248000L | d$start>=31262000L
  mutant <- c(paste0("m",1:4),"ub_mut")
  control <- c(paste0("c",1:4),"ub_ctrl")
  for (i in seq_along(mutant)) {
    m <- d[[mutant[i]]]
    c <- d[[control[i]]]
    normalization <- sum(m[outer])/sum(c[outer])
    d[[paste0("lr_",mutant[i])]] <- log2((m+.5)/(c+.5)/normalization)
  }
  d
}
original <- locus_effects(raw)
collapsed <- locus_effects(unique_pairs)
print(subset(original,!is.na(exons),select=c(start,exons,c1,m1,c2,m2,lr_m1,lr_m2,lr_ub_mut)))
write_precise(original,file.path(out,"locus_effects.tsv"))
write_precise(collapsed,file.path(out,"locus_collapsed.tsv"))
cat(nrow(original),"windows saved under each count definition in",out,"\n")
