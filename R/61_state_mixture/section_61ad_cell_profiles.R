# 61_state_mixture/section_61ad_cell_profiles.R
# How does each normal nucleus contribute to the reweighted ATAC profiles?
# Unit: an insertion count at one reference peak in one atlas nucleus.
# Inputs: 61ac weights, 42a group counts, public RDS or retained profiles, depths and sparse submatrix.
# Outputs: 61_state_mixture/tables/cell_profiles.rds, differentiating.rds, anchor_counts.tsv and coverage.
# Working directory: research/R
# Rscript 61_state_mixture/section_61ad_cell_profiles.R

suppressPackageStartupMessages(library(Matrix))
source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/cell_profiles.R")
out <- "61_state_mixture/tables"
samples <- read.delim(file.path(out,"states.tsv"))
cells <- read.delim(file.path(out,"cell_contributions_model.tsv.gz"))
anchor <- read.delim(file.path(out,"anchor_order.tsv"))$order+1L
weights <- grep("^w_",names(cells),value=TRUE)
counts <- readRDS("42_lineage/tables/counts.rds")
atlas_path <- file.path(atlas_files,"Mouse_Cereb_ATAC_CREs_SE.rds")
retained_depth <- "../investigations/state_mixture/results/anchor_counts.tsv"
stored <- file.path(stored_profiles,"cell_profiles.f8")
focus <- which(cells$state %in% c("P04diff","P07diff","P14diff"))
n_peak <- nrow(counts)
data.table::setDTthreads(1L)
stopifnot(!anyDuplicated(cells$column),!anyDuplicated(anchor),all(cells$column>0))
full <- file.exists(atlas_path)

# 1. The complete matrix supports every peak and cell. The retained
# sparse subset supports only differentiating nuclei at distant elements.
# Keep these measured entries separate from the supplied remainder.
if (full) {
  experiment <- readRDS(atlas_path)
  signal <- SummarizedExperiment::assay(experiment,1L)
  stopifnot(inherits(signal,"dgCMatrix"),identical(colnames(signal)[cells$column],cells$Cell),
            identical(rownames(signal),rownames(counts)))
  sparse <- signal[,cells$column[focus],drop=FALSE][anchor,,drop=FALSE]
  depth <- integer(nrow(cells))
  # Recover the historical random spot check as well as every column sum.
  set.seed(48139)
  for (j in sample(seq_len(ncol(sparse)),50L)) {
    probe <- sample(seq_len(nrow(sparse)),100L)
    stopifnot(all(signal[anchor[probe],cells$column[focus[j]]]==sparse[probe,j]))
  }
} else {
  sparse <- read_differentiating_counts(stored_profiles,rownames(counts)[anchor],cells$Cell[focus])
  supplied <- read.delim(retained_depth)
  stopifnot(all(supplied$column==cells$column))
  depth <- supplied$anchor_count
  # Recompute these cell totals from the individual nonzero counts.
  depth[focus] <- as.integer(Matrix::colSums(sparse))
  cat("Full atlas absent. Supplied",nrow(cells)-length(focus),"other cell depths from",retained_depth,"\n")
}
stopifnot(identical(rownames(sparse),rownames(counts)[anchor]),identical(colnames(sparse),cells$Cell[focus]),
          min(sparse@x)>=1,max(sparse@x)<=5)
saveRDS(sparse,file.path(out,"differentiating.rds"))
cat(nrow(sparse),"distant elements,",ncol(sparse),"differentiating cells,",length(sparse@x),"nonzero entries\n")

# 2. Count profiles from positive mass in each group. With partial inputs,
# import the full-granularity totals in this same order. Replace every
# recoverable entry with a fresh calculation, retaining the others.
n_profile <- sum(vapply(samples$key_id,function(key)
  sum(colSums(cells[cells$key_id==key,weights])>0),0))
if (full) {
  profiles <- matrix(NA_real_,n_peak,n_profile)
} else {
  stopifnot(file.size(stored)==8*n_peak*n_profile)
  profiles <- matrix(readBin(stored,numeric(),n=n_peak*n_profile,size=8L,endian="little"),n_peak)
}
metadata <- support <- list()
j <- 0L
set.seed(44923)
for (g in seq_len(nrow(samples))) {
  state <- samples[g,]
  i <- which(cells$key_id==state$key_id)
  w <- as.matrix(cells[i,weights])
  w <- w[,colSums(w)>0,drop=FALSE]
  stopifnot(nrow(w)==state$n,min(w)>=0,max(abs(colSums(w)-1))<1e-8)
  columns <- j+seq_len(ncol(w))
  recovered <- integer()
  if (full || all(i %in% focus)) {
    observed <- if (full) signal else sparse
    index <- if (full) cells$column[i] else match(i,focus)
    reference <- if (full) seq_len(n_peak) else anchor
    distant <- if (full) anchor else seq_along(anchor)
    rebuilt <- weighted_cells(observed,index,w,distant)
    stopifnot(all(rebuilt$total==counts[reference,state$key_id]))
    depth[i] <- rebuilt$depth
    profiles[reference,columns] <- rebuilt$profiles
    recovered <- reference

    # The original subset check sampled up to 64 columns per group.
    # With sparse inputs we can check the full matrix product instead.
    if (full) {
      sampled <- sample(seq_along(i),min(length(i),64L))
      sub <- signal[,index[sampled],drop=FALSE]
      stopifnot(all(Matrix::colSums(sub[anchor,,drop=FALSE])==depth[i[sampled]]))
      minimum <- as.matrix(sub%*%(w[sampled,,drop=FALSE]/depth[i[sampled]]))
      stopifnot(all(minimum<=rebuilt$profiles/length(anchor)+1e-10))
    } else {
      direct <- as.matrix(sparse[,index,drop=FALSE]%*%(w/depth[i]))*length(anchor)
      stopifnot(max(abs(direct-rebuilt$profiles))<1e-9)
    }
  }
  stopifnot(min(depth[i])>0,sum(depth[i])==state$anchor_signal)
  labels <- sub("^w_","",colnames(w))
  metadata[[g]] <- data.frame(key_id=state$key_id,level=state$state,Sex=state$Sex,
    rule=labels,n=length(i),active=colSums(w>0),min_count=min(depth[i]),
    median_count=median(depth[i]),max_count=max(depth[i]),row.names=NULL)
  support[[g]] <- data.frame(key_id=state$key_id,profiles=ncol(w),nuclei=length(i),
    depths_recomputed=if (length(recovered)) length(i) else 0L,
    entries_recomputed=length(recovered)*ncol(w),entries_supplied=(n_peak-length(recovered))*ncol(w))
  j <- j+ncol(w)
  cat(state$key_id,ncol(w),"profiles,",length(recovered),"fresh peaks each\n")
}
support <- do.call(rbind,support)
stopifnot(j==n_profile,min(profiles)>=0,all(is.finite(profiles)),
          max(abs(colMeans(profiles[anchor,,drop=FALSE])-1))<1e-8,
          all(Matrix::colSums(sparse)==depth[focus]))
write_precise(do.call(rbind,metadata),file.path(out,"cell_profiles.tsv"))
write_precise(data.frame(column=cells$column,anchor_count=depth),file.path(out,"anchor_counts.tsv"))
write_precise(support,file.path(out,"cell_profile_support.tsv"))
saveRDS(profiles,file.path(out,"cell_profiles.rds"))
cat(sum(support$entries_recomputed),"fresh and",sum(support$entries_supplied),"supplied profile values in",out,"\n")
