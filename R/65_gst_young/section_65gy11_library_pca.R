# 65_gst_young/section_65gy11_library_pca.R
# Do three P13 control libraries with many SEACR peaks form a distinct group?
# Unit    A pooled library, scored on the 5,000 most variable eligible regions.
# Inputs  65ga02 autosomal depths, 65ga08 counts, 65gy01 regions and P13 QC sheet.
# Outputs 65_gst_young/tables/ pca_inputs.rds, pca_scores.tsv, pca_variance.tsv,
#         pca_peak_totals.tsv and pca_centroids.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_young/section_65gy11_library_pca.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
lib <- read_gst("library_size.tsv")
seacr <- read.csv(file.path(dpa,"MeCP2_P13/bed_files_QC_summary.csv"))
top_n <- 5000L
min_mean <- 10L

# 1. The P13 summary names each library by its sequencing index.
# Verify index uniqueness before the join. Other collections have
# no corresponding SEACR value in this sheet.
seacr$index <- as.integer(sub(".*index_([0-9]+)_.*","\\1",seacr$file))
stopifnot(!anyDuplicated(seacr$index),!anyDuplicated(lib$index))
lib$seacr_peaks_P13run <- seacr$n_peaks[match(lib$index,seacr$index)]
stopifnot(all(is.na(lib$seacr_peaks_P13run)==(lib$stage!="P13")))
print(lib[lib$stage=="P13",c("track","index","seacr_peaks_P13run")])

# 2. Require a mean of at least ten raw counts in this sample set.
# Add one count before converting to counts per million autosomal
# fragments. Center each region without scaling away its variance.
project <- function(x,samples) {
  stopifnot(identical(colnames(x),samples$track))
  keep <- rowSums(x)>=min_mean*ncol(x)
  # Reuse NumPy's elementwise log2 and row summation primitives.
  # A last-bit difference can reorder tied four-library profiles.
  np <- reticulate::import("numpy",convert=FALSE)
  cpm <- sweep(x[keep,]+1,2,samples$frag_q15,"/")*1e6
  y <- reticulate::py_to_r(np$log2(cpm))
  dimnames(y) <- dimnames(cpm)
  total <- function(z) as.numeric(reticulate::py_to_r(np$sum(z,axis=1L)))
  centered <- y-total(y)/ncol(y)
  v <- total(centered^2)/(ncol(y)-1)
  # Distinct regions can have identical counts in every P12
  # library. Keep the historical NumPy quicksort order for tied
  # variances to make their positions traceable to source rows.
  order0 <- reticulate::py_to_r(np$argsort(np$array(rev(v),dtype="float64"),kind="quicksort"))
  order_v <- length(v)-rev(as.integer(order0))
  stopifnot(all(diff(v[order_v])<=0))
  n <- min(length(v),top_n)
  indices <- order_v[seq_len(n)]
  selected <- y[indices,]
  z <- t(selected-rowMeans(selected))
  decomposition <- svd(z,nu=3L,nv=3L)
  scores <- sweep(decomposition$u,2,decomposition$d[1:3],"*")
  colnames(scores) <- paste0("PC",1:3)
  # The sign of each axis is arbitrary. For reproducible display,
  # orient the largest absolute score in each column positive.
  direction <- apply(scores,2,function(x) sign(x[which.max(abs(x))]))
  scores <- sweep(scores,2,direction,"*")
  share <- decomposition$d^2/sum(decomposition$d^2)
  cat(sum(keep),"eligible,",n,"selected, boundary ties",sum(v==v[indices[n]]),"\n")
  list(scores=scores,share=share,selected=rownames(selected),variance=v,
       eligible=rownames(y),matrix=z,loadings=sweep(decomposition$v,2,direction,"*"))
}

# 3. Estimate correlations with the mutant indicator. Separately
# compute correlations with SEACR counts among P13 samples, which
# the initial analysis described but did not save.
groups <- list(P13=which(lib$stage=="P13"),P12=which(lib$stage=="P12"),all30=seq_len(nrow(lib)))
projected <- scores <- stats <- peaks <- list()
for (set in c("adult","p13")) {
  counts <- gst_counts(set,"q15")
  rownames(counts) <- gst_region(set)$rid
  for (name in names(groups)) {
    d <- lib[groups[[name]],]
    fit <- project(counts[,d$track],d)
    id <- paste(set,name)
    projected[[id]] <- fit
    scores[[id]] <- data.frame(set,libs=name,track=d$track,grp=d$group,genotype=d$genotype,
                        seacr_peaks_P13run=d$seacr_peaks_P13run,fit$scores)
    corr <- as.numeric(cor(fit$scores,as.integer(d$genotype=="mut")))
    stats[[id]] <- data.frame(set,libs=name,pc=c(as.character(1:3),paste0("r_genotype_PC",1:3)),
                      var_explained=c(fit$share[1:3],corr))
    early <- d$stage=="P13"
    if(any(early)) {
      n <- d$seacr_peaks_P13run[early]
      peaks[[id]] <- data.frame(set,libs=name,pc=1:3,n=length(n),
              r_seacr=as.numeric(cor(fit$scores[early,],n)))
    }
  }
}
points <- bind_rows(scores)
centers <- points %>% filter(libs=="all30") %>% group_by(set,grp,genotype) %>%
        summarise(across(PC1:PC3,mean),.groups="drop")
print(centers)
print(bind_rows(peaks))
saveRDS(projected,file.path(young_tables,"pca_inputs.rds"))
write_precise(points,file.path(young_tables,"pca_scores.tsv"))
write_precise(bind_rows(stats),file.path(young_tables,"pca_variance.tsv"))
write_precise(bind_rows(peaks),file.path(young_tables,"pca_peak_totals.tsv"))
write_precise(centers,file.path(young_tables,"pca_centroids.tsv"))
cat("Saved the selected regions, centered matrices and scores in",young_tables,"\n")
