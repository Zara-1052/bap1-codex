# 16_external_rna/section_16r_equal_depth.R
# Does better sampling alone explain a stronger Brd4 RNA association?
# Unit    A physical external library thinned without replacement, then one gene
# Inputs  16c exon counts, 16j matched runs, 16o joint genes and covariates
# Outputs 16_external_rna/stages/TRAP_KD/full_exon_equal_depth_*
# From research/R in mariner_env run   Rscript 16_external_rna/section_16r_equal_depth.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
out <- "16_external_rna/stages/TRAP_KD"
tables <- "16_external_rna/tables"
per_arm <- 6L
iterations <- 100L
seed <- 55017L
np <- reticulate::import("numpy",convert = FALSE)
stream <- pcg64(seed)
meta <- read.delim(file.path(out,"public_contrast_membership.tsv"))
joint <- data.table::fread(file.path(out,"full_exon_joint_gene_effects.tsv.gz"),data.table = FALSE,nThread = 1)
raw <- data.table::fread(file.path(tables,"star_counts_primary.tsv.gz"),data.table = FALSE,nThread = 1)
counts <- as.matrix(raw[-1])
rownames(counts) <- sub("\\..*$","",raw$gene_id)
stopifnot(!anyDuplicated(rownames(counts)))

# 16r.1  Fix the common population and sequencing depth before subsampling
# Use assigned fragments across the full annotation. Restrict to common
# genes only after thinning. The raw library totals include all genes.
groups <- lapply(setNames(rna_panels,rna_panels),function(name) {
  d <- filter(meta,contrast == name)
  list(control = d$run_accession[d$condition == "control"],perturbed = d$run_accession[d$condition == "perturbed"])
})
all_runs <- sort(unique(unlist(groups,use.names = FALSE)),method = "radix")
target <- as.integer(min(colSums(counts[,all_runs])))
common <- sort(Reduce(intersect,split(joint$gid,joint$stage)),method = "radix")
stopifnot(target > 100000L,length(common) > 1000L,all(common %in% rownames(counts)))
cat(length(common),"genes,",length(all_runs),"distinct physical libraries,",target,"assigned fragments per run\n")

# 16r.2  One multivariate hypergeometric draw per physical library
# Each assigned fragment is an item, and each gene is a category. Within
# a replicate, score a shared control with the same integer vector in both
# panels. The random variates use the historical NumPy PCG64 generator.
choose_runs <- function(ids) {
  index <- as.integer(reticulate::py_to_r(stream$choice(length(ids),size = per_arm,replace = FALSE)))+1L
  ids[index]
}
thin_one <- function(vector) {
  stopifnot(all(vector >= 0),sum(vector) >= target)
  if (sum(vector) == target) return(as.integer(vector))
  colors <- np$asarray(vector,dtype = "int64")
  sampled <- stream$multivariate_hypergeometric(colors,target)
  result <- as.integer(reticulate::py_to_r(sampled))
  stopifnot(sum(result) == target,all(result >= 0),all(result <= vector))
  result
}
assignments <- records <- effects <- list()
for (i in seq_len(iterations)) {
  arms <- lapply(groups,function(panel) lapply(panel,choose_runs))
  selected <- sort(unique(unlist(arms,use.names = FALSE)),method = "radix")
  thinned <- vapply(selected,function(id) thin_one(counts[,id]),integer(nrow(counts)))
  rownames(thinned) <- rownames(counts)
  row <- data.frame(iteration = i-1L,assigned_fragments_per_library = target)
  change <- matrix(NA_real_,length(common),length(rna_panels),dimnames = list(common,rna_panels))
  for (panel in rna_panels) {
    control <- arms[[panel]]$control
    kd <- arms[[panel]]$perturbed
    values <- log2(1e6*thinned[common,c(control,kd)]/target+.25)
    change[,panel] <- rowMeans(values[,kd])-rowMeans(values[,control])
    row[[paste0(panel,"_control")]] <- paste(control,collapse = ";")
    row[[paste0(panel,"_perturbed")]] <- paste(kd,collapse = ";")
  }
  assignments[[i]] <- row
  records[[i]] <- data.frame(iteration = i-1L,libraries = length(selected),
    counts_sha256 = digest::digest(writeBin(as.integer(thinned),raw(),size = 4L,endian = "little"),
                                   algo = "sha256",serialize = FALSE))
  effects[[i]] <- change
  if (i %% 10L == 0L) cat(i,"thinning replicates\n")
}
prefix <- file.path(out,"full_exon_equal_depth_")
readr::write_tsv(bind_rows(assignments),paste0(prefix,"sample_assignments.tsv"))
readr::write_tsv(bind_rows(records),paste0(prefix,"count_digests.tsv"))
saveRDS(effects,paste0(prefix,"gene_effects.rds"))

# 16r.3  Residualize every replicate against one fixed per-age design
# The normal reference, Bap1 measurements and external full-depth control
# covariates remain unchanged across draws. This isolates sampling noise.
compare_replicates <- function(age) {
  data <- filter(joint,stage == age)
  data <- data[match(common,data$gid), ]
  stopifnot(identical(data$gid,common))
  design <- cbind(baseline_design(data,paste0(rna_panels,"_baseline")),
                  as.matrix(data[c(normal_terms,specificity_terms)]))
  decomp <- svd(design,nv = 0)
  keep <- decomp$d > max(decomp$d)*max(dim(design))*.Machine$double.eps
  q <- decomp$u[,keep,drop = FALSE]
  residual <- function(x) x-q %*% crossprod(q,x)
  y <- as.numeric(residual(data$bap1))
  bind_rows(lapply(seq_along(effects),function(i) {
    x <- residual(effects[[i]])
    r <- as.numeric(cor(y,x))
    rho <- as.numeric(cor(y,x,method = "spearman"))
    data.frame(stage = age,iteration = i-1L,n_genes = length(y),assigned_fragments_per_library = target,
      n_ctrl = per_arm,n_kd = per_arm,etv1_pearson = r[1],top1_2b_pearson = r[2],brd4_pearson = r[3],
      etv1_spearman = rho[1],top1_2b_spearman = rho[2],brd4_spearman = rho[3],
      brd4_minus_etv1 = r[3]-r[1],etv1_minus_top = r[1]-r[2])
  }))
}
results <- bind_rows(lapply(rna_ages,compare_replicates))
print(results %>% group_by(stage) %>% summarise(brd4_stronger = sum(brd4_minus_etv1 > 0),
      median_difference = median(brd4_minus_etv1),.groups = "drop"))
readr::write_tsv(results,paste0(prefix,"sensitivity.tsv"))
cat("Saved",nrow(results),"stage and replicate estimates under",out,"\n")
