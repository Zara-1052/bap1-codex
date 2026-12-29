# 29_takei/section_29t15a_gene_coverage.R
# How much of each long gene is represented by actual DNA probes?
# Unit    A vM10 gene and its overlap with each targeted 25 kb interval.
# Inputs  10a genes, 19e and 19f long-gene cohorts and weights, 29gt06/08
#         assigned sites, 29t01 probes and the 29t02 granule profile key.
# Outputs 29_takei/tables/transfer/ gene_roster.tsv.gz, per-probe overlaps
#         and the exact gene-to-region weighting matrix for 29t15b.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t15a_gene_coverage.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
source("shared/decimal_input.R")
source("29_takei/image_regions.R")
out <- transfer
long_dir <- "19_long_genes/tables"
timing <- "29_gene_timing/tables"
genes <- fread("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv",na.strings="NA")[chrom %in% autos]
setnames(genes,c("gene_id_unversioned","gene_symbol"),c("gid","name"))
projection <- as.data.table(tsv_decimal(file.path(timing,"gene_cross_weights.tsv.gz")))[scheme=="projection"]
locations <- fread(file.path(timing,"gene_location_sites.tsv.gz"))
regions <- readRDS(file.path(takei_root,"median.rds"))[autosome & cell_type=="Granule"]
targets <- readRDS(file.path(takei_root,"loci.rds"))[in_medians & chrom %in% autos]
coverage_cut <- .75
stopifnot(!anyDuplicated(genes$gid),!anyDuplicated(regions$bin_id),!anyDuplicated(targets,by=c("chrom","start")))

# 29t15a.1  Account for the two long-gene rosters separately ----
# The first attempt combined only the 100 kb panel with the H3K36me2
# projection. Nine genes with primary 25 kb weights were then absent.
# Verify the physical coordinates of both gene sets before their union.
long <- list()
for (name in c("lab100","lab25")) {
  x <- fread(file.path(long_dir,paste0(name,"_genes.tsv.gz")),na.strings="NA")[main==TRUE]
  original <- genes[match(x$gid,gid)]
  stopifnot(!anyDuplicated(x$gid),identical(x$gid,original$gid))
  for (field in c("chrom","start","end","strand")) stopifnot(all(x[[field]]==original[[field]]))
  long[[name]] <- x$gid
}
sites <- locations[match(projection$landmark,landmark)]
stopifnot(identical(sites$id10,projection$id10),!anyDuplicated(sites$ensembl))
first <- union(long$lab100,sites$ensembl)
g <- genes[gid %in% union(first,long$lab25)]
g[,panel_long:=gid %in% long$lab100]
g[,panel_lab25:=gid %in% long$lab25]
g[,panel_K36:=gid %in% sites$ensembl]
j <- match(g$gid,sites$ensembl)
g[,site:=sites$center[j]]
g[,tss25:=sites$tss25[j]]
g[,length:=end-start]
stopifnot(sum(g$panel_K36)==nrow(sites),all(g[panel_K36==TRUE,start<=site & site<end]))
print(g[,.N,by=.(panel_long,panel_lab25,panel_K36)])

# 29t15a.2  Preserve upper and lower mass, including zero assignments ----
# The projected K36 comparison may place a gene in either arm across
# the splits. In the long-gene panels, positive weights indicate Brd
# and negative weights Etv. Carry the signs into separate columns.
weights <- list(K36_high=data.table(gid=sites$ensembl,upper=projection$high,lower=projection$low))
for (roster in names(long)) {
  x <- as.data.table(tsv_decimal(file.path(long_dir,paste0(roster,"_weights.tsv.gz"))))
  for (field in c("primary","external","external_states")) {
    y <- x[x[[field]]!=0]
    v <- y[[field]]
    stopifnot(all(y$panel[v>0]=="Brd"),all(y$panel[v<0]=="Etv"))
    weights[[paste(roster,field,sep="_")]] <- data.table(gid=y$gid,upper=pmax(0,v),lower=pmax(0,-v))
  }
}
for (w in weights) stopifnot(!anyDuplicated(w$gid),all(w$gid %in% g$gid),
        abs(sum(w$upper)-1)<1e-8,abs(sum(w$lower)-1)<1e-8)
missing <- weights$lab25_primary[!gid %in% first]
print(missing)
write_precise(missing,file.path(out,"missing_from_first_gene_roster.tsv"))

# 29t15a.3  Integrate only the exact covered bases of each gene ----
# A terminal probe can cover just a fraction of a gene, and several
# probes can contribute to one 200 kb value. Sum their intersections
# before dividing by that gene's observed sequence length.
parent <- match(targets$bin_id,regions$bin_id)
stopifnot(!anyNA(parent),identical(targets$chrom,regions$chrom[parent]))
hit <- matches(g,targets)
i <- hit$i
j <- hit$j
pieces <- data.table(gid=g$gid[i],locus=targets$locus[j],bin_id=targets$bin_id[j],
      chrom=g$chrom[i],start=pmax(g$start[i],targets$start[j]),end=pmin(g$end[i],targets$end[j]))
pieces[,bp:=end-start]
stopifnot(all(pieces$bp>0))
w <- Matrix::sparseMatrix(i=i,j=parent[j],x=pieces$bp,dims=c(nrow(g),nrow(regions)),
                          dimnames=list(g$gid,regions$bin_id))
g[,covered:=as.numeric(Matrix::rowSums(w))]
g[,fraction:=covered/length]
g[,overlapping_bins:=as.integer(Matrix::rowSums(w>0))]
g[,valid:=fraction>=coverage_cut]
stopifnot(all(g$covered<=g$length))
normalized <- Matrix::Diagonal(x=1/pmax(1,g$covered))%*%w
rownames(normalized) <- g$gid
stopifnot(max(abs(Matrix::rowSums(normalized)-(g$covered>0)))<1e-10)

# 29t15a.4  Locate the summit and the updated TSS by their actual probe ----
# A missing probe is coded as -1. Other indices are zero-based in
# the archived granule row order, never lexicographically sorted.
for (field in c("site","tss25")) {
  query <- data.table(chrom=g$chrom,start=(g[[field]]%/%25000L)*25000L)
  k <- targets[query,on=c("chrom","start"),which=TRUE]
  g[,(paste0(field,"_bin")):=fifelse(is.na(k),-1L,parent[k]-1L)]
}
print(g[panel_K36 & !valid,.(gid,name,length,covered,fraction,site_bin,tss25_bin)])
print(head(pieces[gid==g$gid[1L]]))
write_precise(g,file.path(out,"gene_roster.tsv.gz"))
write_precise(pieces,file.path(out,"gene_probes.tsv.gz"))
saveRDS(list(genes=g,body=normalized,weights=weights),file.path(out,"gene_coverage.rds"))
cat("Saved",nrow(g),"genes and",nrow(pieces),"probe intersections in",out,"\n")
