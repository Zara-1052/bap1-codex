# 29_takei/section_29t12_marker_associations.R
# Which normal image features agree with independent sequencing measurements?
# Unit    A supported autosomal image region, separately for medians and fractions.
# Inputs  29t02 profiles, 29t11 laboratory, developmental and RNA measurements.
# Outputs 29_takei/tables/transfer/ takei_associations.tsv.gz,
#         takei_covariance.tsv and chromosome-specific rank correlations.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t12_marker_associations.R

library(data.table)
setDTthreads(1L)
source("29_takei/image_regions.R")
out <- transfer
markers <- c(primary_channels,secondary_channels)
targets <- unique(c(association_targets,unlist(controls,use.names=FALSE)))
image_features <- unlist(lapply(ensembles,function(cell) paste(cell,markers,sep="_")))
differences <- unlist(lapply(c("specific","PminusG","BminusG"),function(key)
      paste(key,primary_channels,sep="_")))
features <- c(image_features,"Granule_pol_vs_speckle",differences)
autosomes <- paste0("chr",1:19)

# 29t12.1  Inspect one positive control on the common population ----
# A 200 kb median and a fraction of assigned spots above 1.5 use
# different spot populations. Keep the same genomic regions in both.
all_regions <- load_images("median")
d <- supported_regions("median")
excluded <- all_regions[!bin_id %in% d$bin_id]
print(excluded[,.(missing_rna=sum(is.na(rna_c)),missing_pc=sum(is.na(pc_c)))])
print(d[1:5,.(bin_id,clean_tiles,Granule_H3K27ac,ac_c,me3_c,rna_c)])
cat("Granule H3K27ac versus control acetylation, Spearman rho",
    cor(d$Granule_H3K27ac,d$ac_c,method="spearman"),"across",nrow(d),"regions\n")

# 29t12.2  Correlate after recomputing ranks for each omitted chromosome ----
# Average ties within a column. Squaring the leave-one correlations
# around their own mean yields the chromosome jackknife variance.
correlations <- function(values,n_image,ranked=TRUE) {
  if (ranked) values <- apply(values,2L,rank,ties.method="average")
  centered <- sweep(values,2L,colMeans(values),"-")
  z <- sweep(centered,2L,sqrt(colMeans(centered^2)),"/")
  stopifnot(all(is.finite(z)))
  crossprod(z[,seq_len(n_image),drop=FALSE],z[,-seq_len(n_image),drop=FALSE])/nrow(z)
}
association <- function(data) {
  matrix <- as.matrix(data[,c(features,targets),with=FALSE])
  stopifnot(all(is.finite(matrix)),setequal(data$chrom,autosomes))
  n <- length(features)
  rho <- correlations(matrix,n)
  r <- correlations(matrix,n,FALSE)
  omissions <- vapply(autosomes,function(chr) {
    selected <- matrix[data$chrom!=chr,,drop=FALSE]
    as.vector(t(correlations(selected,n)))
  },numeric(n*length(targets)))
  mean_omission <- rowMeans(omissions)
  k <- length(autosomes)
  se <- sqrt((k-1L)/k*rowSums((omissions-mean_omission)^2))
  bound <- qt(.975,k-1L)*se
  result <- data.table(source=rep(features,each=length(targets)),target=rep(targets,n),
                       n=nrow(data),nchr=k,r=as.vector(t(r)),rho=as.vector(t(rho)))
  name <- sub("^[^_]+_","",result$source)
  result[,control:=mapply(function(k,t) t %in% controls[[k]],name,target)]
  result[,secondary:=name %in% secondary_channels]
  result[,low:=rho-bound]
  result[,high:=rho+bound]
  result[,leave_low:=apply(omissions,1L,min)]
  result[,leave_high:=apply(omissions,1L,max)]
  list(values=result,omissions=omissions)
}

# 29t12.3  Also check covariance among image features ----
# Use the 17 measured channels within each of the five cell types.
# These descriptive correlations reveal which proposed explanations
# are difficult to separate on the observed regions.
within_image <- function(data,cell) {
  z <- as.matrix(data[,paste(cell,markers,sep="_"),with=FALSE])
  rho <- cor(z,method="spearman")
  index <- t(combn(seq_along(markers),2L))
  data.table(cell=cell,x=markers[index[,1L]],y=markers[index[,2L]],n=nrow(z),rho=rho[index])
}
associations <- covariance <- list()
for (mode in c("median","fraction")) {
  selected <- supported_regions(mode)
  stopifnot(identical(d$bin_id,selected$bin_id))
  # Re-standardize within the current genomic cohort, including
  # every cell type in the granule-versus-rest calculation.
  selected <- cbind(selected,image_contrasts(selected))
  results <- association(selected)
  subset <- results$values[source %in% c("Granule_H3K27me2","Granule_H3K27me3",
             "Granule_RNAPIISer5-P") & target %in% c("me3_d","P21","rna_c")]
  print(subset[,.(source,target,rho,low,high)])
  for (i in seq_len(nrow(subset))) {
    direct <- cor(selected[[subset$source[i]]],selected[[subset$target[i]]],method="spearman")
    stopifnot(abs(direct-subset$rho[i])<1e-10)
  }
  associations[[mode]] <- results$values
  covariance[[mode]] <- rbindlist(lapply(ensembles,function(cell) within_image(selected,cell)))
  entries <- cbind(results$values[,.(source,target)],as.data.table(results$omissions))
  write_precise(entries,file.path(out,paste0(mode,"_association_omissions.tsv.gz")))
}
all_profiles <- rbindlist(associations,idcol="profile")
stopifnot(!anyDuplicated(all_profiles,by=c("source","target","profile")))
write_precise(all_profiles,file.path(out,"takei_associations.tsv.gz"))
write_precise(rbindlist(covariance,idcol="profile"),file.path(out,"takei_covariance.tsv"))
cat("Saved",nrow(all_profiles),"associations and within-profile correlations in",out,"\n")
