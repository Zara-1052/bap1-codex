# 71_purkinje_sites/region_means.R
# The element and gene tables use separate zero-based row numbers.
# An ID has meaning only with its window type. A valley is indexed
# in the gene table, even if it shares its symbol with a coding body.
source("71_purkinje_sites/strand_matching.R")
pc_tables <- "71_purkinje_sites/tables"
pc_elements <- function() data.table::fread(file.path(pc_tables,"elements.tsv.gz"),na.strings="NA",data.table=FALSE)
pc_genes <- function() data.table::fread(file.path(pc_tables,"gene_regions.tsv.gz"),na.strings="NA",data.table=FALSE)
pc_regions <- function(panel) readRDS(file.path(pc_tables,paste0(panel,".rds")))
pc_libraries <- function() read.delim(file.path(pc_tables,"pool_order.tsv"))

region_windows <- function(genes,elements,core=200L,gap=500L,radius=2000L) {
  stopifnot(core<=gap,gap<radius)
  gene <- data.frame(chrom=genes$chrom,id=seq_len(nrow(genes))-1L,window="gene",
                     start=genes$start,end=genes$end,segment=genes$segment)
  center <- function(width,label) {
    data.frame(chrom=elements$chrom,id=seq_len(nrow(elements))-1L,window=label,
               start=elements$center-width,end=elements$center+width+1L,segment="element")
  }
  rbind(gene,center(core,"core"),center(gap,"inner"),center(radius,"outer"))
}

# Query the plus C position for each measured dyad. The two disjoint
# flanks share one denominator, even if only one side is observed.
window_means <- function(pos,values,regions) {
  stopifnot(length(pos)==nrow(values),!is.unsorted(pos),all(is.finite(values)))
  result <- region_totals(pos,values,regions$start,regions$end)
  n <- result$n
  sums <- result$sums
  inner <- regions$window=="inner"
  outer <- regions$window=="outer"
  stopifnot(identical(regions$id[inner],regions$id[outer]))
  n[outer] <- n[outer]-n[inner]
  sums[outer, ] <- sums[outer,,drop=FALSE]-sums[inner,,drop=FALSE]
  stopifnot(all(n>=0L))
  means <- (100*sums)/ifelse(n>0L,n,NA_integer_)
  region <- regions[c("id","window")]
  region$window[outer] <- "flank"
  data.frame(region,means,n,row.names=NULL,check.names=FALSE)[!inner, ,drop=FALSE]
}

# Pool-level profiles are averaged after the within-region means.
# All four have identical dyad support. A fold uses two pools, one
# female and one male. Retain original sums in their stored order.
lab_groups <- function(full,pools,fold=NULL) {
  use <- if (is.null(fold)) pools else pools[pools$fold==fold, ]
  result <- full[!startsWith(names(full),"lib")]
  for (label in c("eC","eK","aC","aK")) {
    ids <- use$library[use$group==label]
    stopifnot(length(ids)==if (is.null(fold)) 4L else 2L)
    for (mark in pc_marks) {
      columns <- paste0("lib",ids,"_",mark)
      result[[paste(label,mark,sep="_")]] <- Reduce(`+`,full[columns])/length(ids)
    }
  }
  result
}
