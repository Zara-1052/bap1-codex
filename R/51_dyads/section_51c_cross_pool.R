# 51_dyads/section_51c_cross_pool.R
# Do 5mCG and 5hmCG shift together at the same CpG when measured in
# separate libraries? What is left after removing each gene's mean?
# Unit: a dyad or locus, then an autosome for genomic sensitivity.
# Inputs: 51b chromosome matrices and 51a sample order.
# Outputs: 51_dyads/tables/fractions_{products,libraries,omissions}.tsv.gz,
# split_weights.rds, pooled_moments.rds. Working directory: research/R
# Rscript 51_dyads/section_51c_cross_pool.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("51_dyads/contrasts.R")
source("47_progression/measurements.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
folder <- "51_dyads/moments"
data.table::setDTthreads(2L)
metadata <- data.table::fread(file.path(tables,"fractions_matrix.tsv.gz"),data.table=FALSE)
read_moments <- function(chr) {
  path <- file.path(folder,paste0(chr,".rds"))
  hash <- unique(metadata$digest[metadata$chrom==chr])
  stopifnot(identical(hash,digest::digest(file=path,algo="sha256")))
  readRDS(path)
}
packed <- setNames(lapply(autosomes,read_moments),autosomes)

# 1. For one gene panel, measure the change in M in batch 1 and H
# in batch 2 and average with the opposite assignment. The comparison
# using all eight pools on both sides includes their shared noise.
genes <- pool_chromosomes(filter(metadata,panel=="genes",window=="body",series=="all"),packed)
m <- seq(1L,31L,2L)
h <- m+1L
same <- genes$gram$site[m,h,1]
locus <- genes$gram$locus[m,h,1]
cross_batch <- both_directions(by_batch[1,],by_batch[2,])
shared <- both_directions(adult,adult,FALSE)
print(data.frame(sample=pools$sample_id,batch1=by_batch[1,],batch2=by_batch[2,]))
print(data.frame(split=c("batches","shared"),site=c(sum(same*cross_batch),sum(same*shared)),
                 locus=c(sum(locus*cross_batch),sum(locus*shared))))

# 2. Use one prespecified weight per combination of libraries. Each
# early split takes one of the two pools per sex and genotype. Average
# those 16 choices within a single estimate.
splits <- list(adult_batch=cross_batch,adult_sex=both_directions(by_sex[1,],by_sex[2,]),
   adult_shared=shared,P12_shared=both_directions(p12,p12,FALSE),early_late=both_directions(adult,p12))
early_splits <- lapply(age_halves(),function(group) {
  a <- group[[1]]["ym",]-group[[1]]["yc",]
  b <- group[[2]]["ym",]-group[[2]]["yc",]
  d1 <- group[[1]]["ac",]-group[[1]]["yc",]
  d2 <- group[[2]]["ac",]-group[[2]]["yc",]
  stopifnot(all((a+b)/2==p12),all((d1+d2)/2==maturation))
  list(P12_split=both_directions(a,b),control_ages=both_directions(d1,d2),
       interaction=both_directions(by_batch[1,]-a,by_batch[2,]-b),
       age_late=(both_directions(d1,by_batch[2,])+both_directions(d2,by_batch[1,]))/2)
})
for (name in names(early_splits[[1]]))
  splits[[name]] <- Reduce("+",lapply(early_splits,"[[",name))/16

# 3. Is the pattern concentrated in a single comparison? Take the
# four possible cross-batch pairs, a technical batch contrast and
# reversals of the female genotype labels as diagnostics.
for (i in c(1,3)) for (j in c(2,4))
  splits[[paste0("adult_pair_",i-1L,"_",j-1L)]] <- both_directions(pairs[i,],pairs[j,])
stopifnot(all(cross_batch==Reduce("+",splits[grep("adult_pair",names(splits))])/4))
splits$batch_contrast <- both_directions(colMeans(sample_unit[c(10,12),]-sample_unit[c(9,11),]),
                                         colMeans(sample_unit[c(14,16),]-sample_unit[c(13,15),]))
flips <- list(female_flip=c(-1,-1,1,1),B1_F_flip=c(-1,1,1,1),B2_F_flip=c(1,-1,1,1))
for (name in names(flips)) {
  w <- pairs*flips[[name]]
  splits[[name]] <- both_directions(colMeans(w[c(1,3),]),colMeans(w[c(2,4),]))
}
for (name in names(splits)) {
  stopifnot(all(colSums(splits[[name]])==0))
  if (!grepl("shared",name)) stopifnot(all(diag(splits[[name]])==0))
}
saveRDS(splits,file.path(tables,"split_weights.rds"))
coefficients <- vapply(splits,as.vector,numeric(256))

# 4. Subtract the outer product of grand means to center across
# observations. For regions with two or more sites, contrast the
# identical dyad with a *different* one in the same region.
components <- function(moments) {
  gram <- moments$gram
  grand <- vapply(seq_len(20),function(i) tcrossprod(moments$means[i,]),matrix(0,32,32))
  gram$across <- gram$site-grand
  if (moments$header$series=="dyad_weighted") {
    prior <- grand
    for (term in c("25000","5000","1000","200","site")) {
      gram[[paste0("to_",term)]] <- gram[[term]]-prior
      prior <- gram[[term]]
    }
    recovered <- Reduce("+",gram[startsWith(names(gram),"to_")])
    stopifnot(max(abs(recovered-gram$across))<1e-8)
  } else {
    gram$within <- gram$site-gram$locus
    gram$between <- gram$locus-grand
    if ("other" %in% names(gram)) gram$site_minus_other <- gram$site-gram$other
  }
  gram
}

# 5. Columns of each score matrix represent the 17 contrast choices.
# Rows represent the full estimate and each chromosome left out.
# Negative diagonal estimates can occur with disjoint samples.
score_products <- function(H) {
  score <- function(i,j) crossprod(matrix(H[i,j,],nrow=256),coefficients)
  M2 <- score(m,m)
  H2 <- score(h,h)
  MH <- score(m,h)
  S2 <- M2+H2+2*MH
  length_product <- sqrt(pmax(M2,0)*pmax(H2,0))
  cosine <- ifelse(length_product>0,MH/length_product,NA_real_)
  list(M2=M2,H2=H2,MH=MH,S2=S2,cosine=cosine)
}
describe <- function(x,name) {
  leave <- x[-1,,drop=FALSE]
  half <- qt(.975,18)*sqrt(18/19*colSums(sweep(leave,2,colMeans(leave))^2))
  result <- data.frame(value=x[1,],lo=x[1,]-half,hi=x[1,]+half,
                       omit_min=apply(leave,2,min),omit_max=apply(leave,2,max),row.names=NULL)
  names(result) <- paste0(name,c("","_lo","_hi","_omit_min","_omit_max"))
  result
}

# 6. Keep the moment matrices for alternative contrasts. The 25 kb
# decomposition differs from the equal-bin comparison because it
# preserves each CpG's original weight through all spatial scales.
groups <- distinct(metadata,panel,window,series) %>% arrange(panel,window,series,.locale="C")
products <- libraries <- omissions <- summaries <- list()
for (i in seq_len(nrow(groups))) {
  group <- groups[i,]
  key <- paste(group$panel,group$window,group$series)
  use <- metadata$panel==group$panel & metadata$window==group$window & metadata$series==group$series
  x <- pool_chromosomes(metadata[use,],packed)
  summaries[[key]] <- x
  libraries[[key]] <- data.frame(x$header,library=pools$sample_id,pools[c("stage","batch","sex","condition")],
                                 mc=x$means[1,m],hmc=x$means[1,h])
  matrices <- components(x)
  for (component in names(matrices)) {
    label <- paste(key,component)
    scores <- score_products(matrices[[component]])
    estimates <- do.call(cbind,unname(Map(describe,scores,names(scores))))
    products[[label]] <- data.frame(x$header,component,split=names(splits),estimates,check.names=FALSE)
    for (split in c("adult_batch","P12_split")) {
      values <- lapply(scores,function(z) z[-1,split])
      omissions[[paste(label,split)]] <- data.frame(x$header,component,split,omitted=autosomes,values)
    }
  }
}
result <- bind_rows(products)
print(result %>% filter(panel %in% c("genes","grid","atac_loss","atac_gain"),series=="all",
              split=="adult_batch",component %in% c("site","locus","within")) %>%
      dplyr::select(panel,window,component,n,n_site,MH,MH_lo,MH_hi))
saveRDS(summaries,file.path(tables,"pooled_moments.rds"))
write_precise(result,file.path(tables,"fractions_products.tsv.gz"),10)
write_precise(bind_rows(libraries),file.path(tables,"fractions_libraries.tsv.gz"),10)
write_precise(bind_rows(omissions),file.path(tables,"fractions_omissions.tsv.gz"),10)
cat("Saved",nrow(result),"products and all reference-split omissions in",tables,"\n")
