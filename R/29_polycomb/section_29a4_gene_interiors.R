# 29_polycomb/section_29a4_gene_interiors.R
# How much gene-body sequence can measure a response away from every focal H2AK119ub summit?
# Unit    One complete 1 kb autosomal tile inside exactly one protein-coding gene.
# Inputs  03a genes and peaks, 03b common tile grid and 29c04 masks.
# Outputs 29_polycomb/tables/interior/ tile memberships, coverage and disjoint or distant denominators.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a4_gene_interiors.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/interior"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genes <- m25()
masks <- readRDS("29_coding/tables/masks.rds")
regions <- function(mark) fread(file.path("03_regions/tables",paste0(mark,".tsv.gz")))
focal <- centered_region(regions("ub")[valid_summit==TRUE],2000L)
active <- rbindlist(lapply(c("atac","ac","islands"),function(name) regions(name)[,..coordinates]))
active[,start:=start-2000L]
active[,end:=end+2000L]

# 29a4.1  Each accepted 1 kb tile must fit inside a unique gene ----
# Require the entire tile to lie at least 2 kb from both ends.
# Drop any overlap with an artifact or assembly gap. A more distant
# panel also excludes windows near accessibility, H3K27ac or islands.
interior_tiles <- function(chr) {
  x <- as.data.table(read_tiles(chr))[,.(chrom,start,end,nref,ncg)]
  x[,tile:=.I-1L]
  stopifnot(all(x$start==x$tile*1000L),all(x$chrom==chr))
  g <- genes[chrom==chr]
  hit <- matches(x,g)
  i <- hit$i
  j <- hit$j
  unique_gene <- tabulate(i,nbins=nrow(x))[i]==1L
  keep <- unique_gene & x$start[i]>=g$start[j]+2000L & x$end[i]<=g$end[j]-2000L
  inside <- x[i[keep]]
  inside[,ensembl:=g$ensembl[j[keep]]]
  inside[,clean:=clear_of_masks(inside,masks)]
  inside[,focal:=touching(inside,focal)>0L]
  inside[,active:=touching(inside,active)>0L]
  inside[,disjoint:=clean & !focal]
  inside[,distant:=disjoint & !active]
  stopifnot(!anyDuplicated(inside$tile),all(inside$end-inside$start==1000L))
  inside
}

# 29a4.2  Keep exclusions beside accepted tiles ----
# Later signal estimates use equal weights for tiles but weight DNA
# by contributing CpGs. Show both denominators for every gene.
records <- list()
for (chr in autos) {
  x <- interior_tiles(chr)
  if (chr=="chr1") print(head(x))
  saveRDS(x,file.path(out,paste0(chr,".rds")))
  records[[chr]] <- rbindlist(lapply(c("disjoint","distant"),function(label) {
    eligible <- x[[label]]
    by_gene <- x[eligible,.(tiles=.N,nref=sum(nref),ncg=sum(ncg)),by=.(chrom,ensembl)]
    by_gene[,definition:=label]
    by_gene
  }))
  cat(chr,nrow(x),"interior candidates,",sum(x$disjoint),"disjoint and",sum(x$distant),"distant\n")
}
blocks <- rbindlist(records)
summary <- blocks[,.(n=.N,n5=sum(tiles>=5L),tiles=sum(tiles),cg=sum(ncg)),by=.(chrom,definition)]
write_precise(blocks,file.path(out,"genes.tsv.gz"))
write_precise(summary,file.path(out,"interior_coverage.tsv"))
cat("Saved interior tile criteria and support in",out,"\n")
