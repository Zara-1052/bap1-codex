# From research/R   Rscript verification/rna/check_67p_records.R
source("verification/rna/snp_checks.R")
root <- "67_snp_blocks/regional"
checks <- list()
data.table::setDTthreads(1L)
changes <- list()
for (label in c("first","s11","k6")) {
  folder <- file.path(root,label)
  source <- if (label=="first") review67 else file.path(review67,label)
  for (name in c("window_calls.tsv.gz",if (label!="first") "atacmut1_core.tsv")) {
    d <- read67(name,folder)
    old <- read67(name,source)
    if (name=="window_calls.tsv.gz") {
      id <- with(old,paste(lib,chrom,mb,sep="|"))
      stopifnot(identical(id,with(d,paste(lib,chrom,mb,sep="|"))))
    } else {
      id <- old$interval
      stopifnot(identical(id,d$interval))
      if (label=="s11") d$ATACmut1_reads <- as.numeric(d$ATACmut1_reads)
    }
    x <- display67(d[names(old)],4L)
    for (field in names(old)) {
      a <- x[[field]]
      b <- old[[field]]
      bad <- which(a!=b | xor(is.na(a),is.na(b)))
      if (!length(bad)) next
      changes[[length(changes)+1L]] <- data.frame(version=label,file=name,field,id=id[bad],
        recalculated=d[[field]][bad],shown=a[bad],historical=b[bad])
    }
  }
}
records <- do.call(rbind,changes)
print(table(records$field,records$version))
write_precise(records,"verification/rna/67p_records.tsv.gz")
# Check both plotted stages against an independently collected result.
extra <- subset(read67("67p_added_genes.tsv","verification/rna"),model=="retained")
plotted <- read67("boundary_plot_genes.tsv",root)
checks$subset <- compare_sheet(plotted[names(extra)],extra,"eight newly included genes",key="gene_id")
fig <- read67("boundary_plot_odds.tsv",root)
expected <- subset(read67("alternatives.tsv","verification/rna/iterations/67_boundaries"),
  model=="retained" & background=="genome" & (assignment=="midpoint" | (assignment=="contained" & rule=="minority_core")))
checks$odds <- compare_sheet(fig[names(expected)],expected,"plotted conditional estimates",
                             key=c("assignment","rule"),atol=1e-9,rtol=1e-9,hits=c("p","holm_four"))
stopifnot(identical(fig$counts,with(fig,sprintf("%d / %d",hits,inside))))
hits <- read67("overlapping_hits.tsv",root)
exact <- GenomicRanges::GRanges(hits$chrom,IRanges::IRanges(hits$start+1L,hits$end))
groups <- GenomicRanges::reduce(exact,min.gapwidth=0L,ignore.strand=TRUE)
id <- S4Vectors::subjectHits(GenomicRanges::findOverlaps(exact,groups,ignore.strand=TRUE))
checks$groups <- compare_sheet(hits[c("region","overlapping_hits")],
  data.frame(region=id,overlapping_hits=tabulate(id)[id]),"overlapping positive genes")
write_checks(do.call(rbind,checks),"verification/rna/67p_records.tsv")
