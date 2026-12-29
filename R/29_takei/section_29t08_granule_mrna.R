# 29_takei/section_29t08_granule_mrna.R
# Why might the two granule clusters have different image profiles?
# Unit is one nucleus with a processed 49-marker mRNA vector.
# Inputs are the retained H5AD clustering object and published cell labels.
# Outputs are tables/granule_mrna.tsv.gz, granule_groups.tsv, granule_markers.tsv,
# granule_scale.tsv and granule_distribution.tsv. None assigns a cell an age.
# Working directory is research/R
# Rscript 29_takei/section_29t08_granule_mrna.R

library(data.table)
setDTthreads(2L)
source("29_takei/spatial_inputs.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
out <- "29_takei/tables"
file <- file.path(study,"clustering.h5ad")
label_file <- file.path(study,"clustering.csv")
features <- c("nuc_volume(um3)","n_positive","n_nonzero","total_signal","x","y","z")
selected_genes <- c("Gabra6","Reln","Pcp2","Gad1","Aqp4","Eomes")

# 29t08.1  Recover identity and assignments from a separate source ----
# The mRNA object uses names with four integer fields and category codes
# that start at zero. Keep these labels independent until the CSV join.
h5 <- reticulate::import("h5py",convert=FALSE)
h <- h5$File(file,"r")
read_strings <- function(node) {
  all_rows <- reticulate::py_eval("slice(None)",convert=FALSE)
  as.character(unlist(reticulate::py_to_r(reticulate::py_get_item(node$asstr(),all_rows)$tolist())))
}
stopifnot(reticulate::py_to_r(h[["obs"]]$attrs[["_index"]])=="cell_name",
          reticulate::py_to_r(h[["var"]]$attrs[["_index"]])=="geneID")
id <- read_strings(h[["obs/cell_name"]])
stopifnot(all(grepl("^[0-9]+_[0-9]+_[0-9]+-[0-9]+$",id)))
metadata <- as.data.table(lapply(tstrsplit(id,"[_-]"),as.integer))
setnames(metadata,c("fov","cellID","rep","batch_id"))
for (key in c("leiden","batch")) {
  node <- h[[paste0("obs/",key)]]
  values <- as.integer(read_strings(reticulate::py_get_item(h,node$attrs[["categories"]])))
  code <- read_h5(file,paste0("obs/",key))
  stopifnot(all(code>=0 & code<length(values)))
  metadata[,(key):=values[code+1L]]
}
genes <- read_strings(h[["var/geneID"]])
h$close()
umap <- read_h5(file,"obsm/X_umap")
abundance <- read_h5(file,"X")
stopifnot(!anyDuplicated(metadata,by=identity_fields),all(metadata$rep==metadata$batch),
          all(metadata$batch_id==metadata$batch),!anyDuplicated(genes),
          ncol(abundance)==length(genes),nrow(abundance)==nrow(metadata),
          all(is.finite(abundance)),all(abundance>=0))
colnames(abundance) <- genes
labels <- takei_csv(label_file)
stopifnot(!anyDuplicated(labels,by=identity_fields),nrow(labels)==nrow(metadata))
aligned <- labels[metadata[,..identity_fields],on=identity_fields]
setcolorder(aligned,identity_fields)
stopifnot(all(aligned$leiden==metadata$leiden),all(aligned$batch==metadata$batch),
          all(abs(aligned$umap_1-umap[,1L])<1e-5),all(abs(aligned$umap_2-umap[,2L])<1e-5))
cat(nrow(aligned),"cell labels,",length(genes),"mRNA markers, range",range(abundance),
    "fraction zero",mean(abundance==0),"integer",mean(abundance==round(abundance)),"\n")
print(quantile(rowSums(abundance),c(0,.1,.25,.5,.75,.9,1)))
cat("Distinct expression values",uniqueN(as.vector(abundance)),"\n")
print(head(sort(unique(as.vector(abundance))),30L))

# 29t08.2  Separate breadth of signal from marker-specific differences ----
# These values contributed to clustering. Comparing the groups describes
# the clusters and cannot validate them independently.
aligned[,n_positive:=rowSums(abundance>0)]
aligned[,n_nonzero:=rowSums(abundance!=0)]
aligned[,total_signal:=rowSums(abundance)]
cells <- cbind(aligned,as.data.table(abundance))
singlets <- cells[doublet==0]
granule <- singlets[leiden %in% 0:1]
write_precise(granule,file.path(out,"granule_mrna.tsv.gz"))
group_medians <- granule[,c(list(n=.N),lapply(.SD,median)),by=.(rep,fov,leiden),.SDcols=features]
setcolorder(group_medians,c("rep","fov","n","leiden"))
write_precise(group_medians,file.path(out,"granule_groups.tsv"))
print(granule[,lapply(.SD,median),by=.(rep,leiden),.SDcols=features])

# Compare cluster 1 minus cluster 0 within each field, then give each
# field equal weight. The standard deviation is across both clusters
# in that field and uses n-1 degrees of freedom.
differences <- granule[,{
  in_zero <- leiden==0L
  stopifnot(any(in_zero),any(!in_zero))
  rbindlist(lapply(c(features,genes),function(marker) {
    y <- .SD[[marker]]
    a <- y[in_zero]
    b <- y[!in_zero]
    observed <- mean(b)-mean(a)
    spread <- sd(y)
    data.table(n_0=length(a),n_1=length(b),marker=marker,mean0=mean(a),mean1=mean(b),
       mean_diff=observed,sd=spread,standardized=if (spread>0) observed/spread else NA_real_,
       median0=median(a),median1=median(b),zero0=mean(a==0),zero1=mean(b==0))
  }))
},by=.(rep,fov),.SDcols=c("leiden",features,genes)]
write_precise(differences,file.path(out,"granule_markers.tsv"))
common <- dcast(differences[,.(estimate=mean(standardized,na.rm=TRUE)),by=.(marker,rep)],marker~rep,value.var="estimate")
core <- common[marker %in% genes & is.finite(get("1")) & is.finite(get("2"))]
print(common[marker %in% features])
cat(nrow(core),"markers with finite standardized differences in both animals, rank correlation",
    cor(core[["1"]],core[["2"]],method="spearman"),"\n")
write_precise(common,file.path(out,"granule_field_averages.tsv"))

# 29t08.3  Check possible prior normalization in the clustering matrix ----
# A nearly constant sum after one inverse transformation is a clue to
# scaling. Values here remain processed signals, including after expm1.
x <- as.matrix(singlets[,..genes])
scales <- list(stored=x,natural=expm1(x),base2=2^x-1)
scale_checks <- rbindlist(lapply(names(scales),function(scale) {
  a <- scales[[scale]]
  floor <- apply(a,1L,function(v) min(v[v>0],Inf))
  relative <- a/floor
  largest_residual <- apply(abs(relative-round(relative)),1L,max)
  total <- rowSums(a)
  rbindlist(lapply(sort(unique(singlets$leiden)),function(group) {
    rows <- which(singlets$leiden==group)
    v <- total[rows]
    data.table(transform=scale,cluster=group,n=length(v),median=median(v),
               min=min(v),max=max(v),mean=mean(v),sd=sqrt(mean((v-mean(v))^2)),
               constant_fraction=mean(abs(v-median(v))<.001),
               possible_integer=sum(largest_residual[rows]<.001),zero_rate=mean(a[rows,]==0))
  }))
}))
print(scale_checks[cluster %in% 0:1])
write_precise(scale_checks,file.path(out,"granule_scale.tsv"))

# 29t08.4  Count jointly positive nuclei and inspect six lineage markers ----
distribution <- granule[,{
  values <- list(n=.N,median_positive=median(n_positive),all_positive=sum(n_positive==length(genes)),
                 above40=sum(n_positive>=40),below25=sum(n_positive<=25),
                 nuclear_volume=median(get("nuc_volume(um3)")))
  for (gene in selected_genes) {
    signal <- get(gene)
    values[[paste0(gene,"_positive")]] <- sum(signal>0)
    values[[paste0(gene,"_median")]] <- median(signal)
  }
  values
},by=.(rep,fov,cluster=leiden)]
write_precise(distribution,file.path(out,"granule_distribution.tsv"))
print(distribution[,.(n=sum(n),all_positive=sum(all_positive),Gabra6_positive=sum(Gabra6_positive)),
                   by=.(rep,cluster)])
print(granule[,lapply(.SD,median),by=.(rep,leiden),.SDcols=selected_genes])
cat("Saved granule mRNA profiles in",out,"\n")

