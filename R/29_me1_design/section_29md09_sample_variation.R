# 29_me1_design/section_29md09_sample_variation.R
# What explains sample separation before and after selecting on the measured response?
# Unit    an H3K27me1 library score or share of total squared variation
# Inputs  29md01 matrices, 29md08 sample scales and selection masks, 29md05 ordered PCA symbols
# Outputs 29_me1_design/tables/ me1_pca_summary.tsv, me1_pca_samples.tsv and sequential design columns
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md09_sample_variation.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/collection_models.R")
out <- me1_root
source_points <- fread(file.path(out,"figure_pca_points.tsv"))[archive=="v2"]
source_points <- source_points[c(5:8,1:4)]
roster <- me1_input("coding")$meta
selections <- c("all","tested","archive","date_adjusted_calls")
normalizations <- c("raw","depth","TMM","median_ratio")

# 29md09.1  Distinguish PCA from a sequential variance partition ----
# Center every region across libraries. Project onto the
# orthogonal directions genotype, collection and finally sex.
# Age coincides with collection. There are no P78 females.
design <- with(roster,cbind(intercept=1,genotype=group,collection=date,sex_after_collection=female))
basis <- qr.Q(qr(design))
colnames(basis) <- colnames(design)
stopifnot(max(abs(crossprod(basis)-diag(4)))<1e-8)
print(cbind(roster[,.(key,age,sex,condition)],as.data.table(basis)))
write_precise(cbind(roster[,.(key)],as.data.table(basis)),file.path(out,"sequential_design.tsv"))

sample_variation <- function(y,key) {
  x <- y-rowMeans(y)
  total <- sum(x^2)
  scores <- x%*%basis
  fraction <- colSums(scores^2)/total
  residual <- x-scores%*%t(basis)
  remaining <- 1-sum(fraction)
  stopifnot(abs(fraction[1L])<1e-8,abs(remaining-sum(residual^2)/total)<1e-9)
  decomposition <- svd(t(x),nu=2L,nv=0L)
  stopifnot(abs(sum(decomposition$d^2)/total-1)<1e-9)
  pc1 <- decomposition$u[,1L]*decomposition$d[1L]
  pc2 <- decomposition$u[,2L]*decomposition$d[2L]
  # Resolve arbitrary SVD signs using genotype and collection.
  # Color and drawing order do not independently identify the
  # four individual preparations in each archived group.
  group <- roster$group
  age <- roster$date
  if (cor(pc1,group)<=0) pc1 <- -pc1
  if (cor(pc2,age)<=0) pc2 <- -pc2
  result <- data.table(n=nrow(y),pc1=decomposition$d[1L]^2/total,pc2=decomposition$d[2L]^2/total,
      rho1_group=cor(pc1,group),rho2_group=cor(pc2,group),
      rho1_collection=cor(pc1,age),rho2_collection=cor(pc2,age),
      full_sep_pc1=min(pc1[group==1])>max(pc1[group==0]),
      genotype=fraction[2L],collection=fraction[3L],sex_after_collection=fraction[4L],
      residual=remaining,source_x=cor(-source_points$x,pc1),source_y=cor(-source_points$y,pc2))
  sample <- cbind(roster[,.(key,age,collection,condition,sex,rep)],pc1=pc1,pc2=pc2,
                     mean_abs_residual=colMeans(abs(residual)))
  list(row=cbind(key,result),samples=cbind(key,sample))
}

# 29md09.2  Cross the selection rules with three transformations ----
# DiffBind's candidate display uses log2 of counts floored at
# one. The +0.5 and linear versions ask whether low or very
# large counts explain the profile.
fits <- list()
for (region in c("ref_raw","coding")) {
  panel <- me1_input(region)
  y <- panel$counts
  sets <- fread(file.path(out,paste0("pca_regions_",region,".tsv.gz")))
  size <- fread(file.path(out,paste0("pca_scales_",region,".tsv")),dec=".")
  stopifnot(identical(sets$id,rownames(y)),identical(size$key,colnames(y)))
  for (scale_name in normalizations) for (group in selections) {
    z <- sweep(y[sets[[group]],],2L,size[[scale_name]],"/")
    transformed <- list(log2=log2(pmax(z,1)),log2p5=log2(z+.5),linear=z)
    for (method in names(transformed)) {
      fields <- data.table(scope=region,normalization=scale_name,selection=group,transform=method)
      fits[[length(fits)+1L]] <- sample_variation(transformed[[method]],fields)
    }
  }
}
summary <- rbindlist(lapply(fits,"[[","row"))
single <- rbindlist(lapply(fits,"[[","samples"))
print(summary[scope=="ref_raw" & normalization=="depth" & transform=="log2",
      .(selection,n,pc1,pc2,rho1_group,rho1_collection,genotype,collection,source_x)])
write_precise(summary,file.path(out,"me1_pca_summary.tsv"))
write_precise(single,file.path(out,"me1_pca_samples.tsv"))
cat("Saved",nrow(summary),"PCA fits and",nrow(single),"library scores in",out,"\n")
