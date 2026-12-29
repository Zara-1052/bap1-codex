# 29_methyl/section_29mr07_counts_and_overlaps.R
# What changes if overlapping windows or repeated 25 kb bins each count only once?
# Unit    one chosen 4,001 bp window with a count and physical denominator for each outcome
# Inputs  29m1 keys, 29r raw H3K27me3 matrices and denominators, 29w01 RNA, 34b bins and 10 RNA tables
# Outputs 29_methyl/tables/ independent count matrices, membership and eligible sample records
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr07_counts_and_overlaps.R

library(data.table)
setDTthreads(1L)
source("29_methyl/four_arms.R")
out <- methyl_root
raw <- "29_raw/tables/precision"
local <- "29_polycomb/tables/window_rna"
rna <- "10_rna/tables"
held <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=4L),c(3L,5:7))
meta <- fread(file.path(rna,"public_rnaseq_biology.tsv"),colClasses="character")[match(held,public_name)]
genes <- fread(file.path(rna,"salmon_joint_unadjusted_normalized_counts.tsv"),dec=".")
bins <- fread("34_regional/tables/rna_bin_logcpm.tsv.gz",dec=".")
counts <- fread(file.path(local,"window_rna_counts.tsv.gz"))[region=="local"]
depth <- fread(file.path(local,"window_rna_metadata.tsv"),dec=".")[match(held,sample)]
stopifnot(identical(meta$public_name,held),identical(depth$sample,held),all(meta$stage=="adult"),
     identical(meta$condition,rep(c("ctrl","mut"),each=4L)),!anyDuplicated(bins,by=c("chrom","start")))
rna_key <- meta[,.(sample=public_name,condition,collection=paste(age_days,sex,birth_date,collection_date))]

# 29mr07.1  Meet the same coordinates in three independent inputs ----
# The ID alone would not detect an off-by-one interval.
# A broad RNA value uses the single bin containing the summit,
# even when the 4,001 bp window straddles a 25 kb boundary.
same_window <- function(x,key) {
  stopifnot(!anyDuplicated(x$landmark))
  z <- x[match(key$landmark,landmark)]
  bad <- which(is.na(z$landmark) | z$chrom!=key$chrom | z$start!=key$start | z$end!=key$end)
  if (length(bad)) stop("Inconsistent interval at ",key$landmark[bad[1L]])
  z
}
histone <- list()
for (age in c("early","adult")) {
  prefix <- file.path(raw,paste0("raw_",age,"_"))
  s <- fread(paste0(prefix,"samples.tsv"))[order(condition,rep)]
  z <- fread(paste0(prefix,"active_map30.tsv.gz"),dec=".")
  stopifnot(all(z$end-z$start==4001L),identical(s$condition,rep(c("ctrl","mut"),each=4L)),
            all(s$rep==rep(1:4,2L)))
  histone[[age]] <- list(samples=s,sites=z)
}

# 29mr07.2  Count every other interval intersecting the window ----
# For [start,end), a neighboring start exactly at end is outside.
# Subtract the interval itself from the count. Also count the
# number of selected centers occupying the same genomic bin.
for (population in c("main","genes")) {
  key <- fread(file.path(fixed_root,paste0("methyl_keys_",population,".tsv")),dec=".")
  stopifnot(all(key$assignments==288L),!anyDuplicated(key$landmark))
  key[,bin_start:=as.integer((center%/%25000L)*25000L)]
  key[,bin_size:=.N,by=.(chrom,bin_start)]
  key[,overlaps:=findInterval(end-1L,sort(start))-findInterval(start,sort(end))-1L,by=chrom]
  key[,unique_bin:=as.integer(bin_size==1L)]
  key[,equal_bins:=1/bin_size]
  key[,disjoint:=as.integer(overlaps==0L)]
  key[,all:=1L]
  stopifnot(min(key$overlaps)>=0L)
  if (population=="genes") stopifnot(all(key$unique_bin==1L),all(key$disjoint==1L))
  print(key[,.(population,n=.N,single=sum(unique_bin),nonoverlap=sum(disjoint))])
  print(head(key[bin_size>1L,.(landmark,chrom,center,bin_start,bin_size,overlaps)]))

  # 29mr07.3  Recover rates, then apply the log at the intended stage ----
  # Use autosomal midpoint depths for H3K27me3. Local RNA
  # divides by the effective depth of its 25 kb assay.
  # Broad RNA is already log CPM. Whole-gene RNA uses +0.5.
  observed <- list()
  for (age in names(histone)) {
    z <- same_window(histone[[age]]$sites,key)
    s <- histone[[age]]$samples
    rates <- sweep(as.matrix(z[,s$key,with=FALSE]),2L,s$map30,"/")*1e6
    info <- s[,.(sample=key,condition,collection=paste(collection_date,sex))]
    observed[[age]] <- list(rate=rates,meanlog=log2(rates+.25),meta=info)
  }
  local_window <- same_window(counts,key)
  rates <- sweep(as.matrix(local_window[,..held]),2L,depth$effective,"/")*1e6
  observed$rna_exact <- list(rate=rates,meanlog=log2(rates+.25),meta=rna_key)
  j <- bins[key,on=c("chrom","start"="bin_start"),which=TRUE]
  stopifnot(!anyNA(j),length(j)==nrow(key),identical(bins$chrom[j],key$chrom),
         all(bins$start[j]==key$bin_start),all(key$center>=bins$start[j] & key$center<bins$end[j]))
  key[,bin_row:=j]
  observed$rna_25kb <- list(meanlog=as.matrix(bins[j,..held]),meta=rna_key)
  if (population=="genes") {
    k <- match(key$id10,genes$gene_id)
    stopifnot(!anyNA(k),!anyDuplicated(k))
    gene <- as.matrix(genes[k,meta$accession,with=FALSE])
    observed$gene_RNA <- list(meanlog=log2(gene+.5),meta=rna_key)
  }
  for (p in observed) {
    stopifnot(all(is.finite(p$meanlog)),ncol(p$meanlog)==8L,
          identical(p$meta$collection[1:4],p$meta$collection[5:8]))
  }
  write_precise(key,file.path(out,paste0("window_membership_",population,".tsv.gz")))
  saveRDS(list(key=key,observed=observed),file.path(out,paste0("assays_",population,".rds")))
}
cat("Saved independent score inputs and window selections in",out,"\n")
