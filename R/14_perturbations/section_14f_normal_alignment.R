# 14_perturbations/section_14f_normal_alignment.R
# Do normal granule-state changes account for the selected RNA associations?
# Unit    Autosomal coding gene with a Bap1 effect and normal donor contrast
# Inputs  14b,c assignments and effects, 10d adult transcript estimates, 15b edgeR fits
# Outputs 14_perturbations/tables/sepp_bap1_*, sepp_adjusted_published_sets.tsv
# From research/R in mariner_env run   Rscript 14_perturbations/section_14f_normal_alignment.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("14_perturbations/library_scores.R")
out <- "14_perturbations/tables"
reference <- "15_cell_identity/tables"
state_features <- c("P7_diff2_vs_GCP","P14_defined_vs_diff2","adult_vs_P14_defined")
stages <- c("adult","adult_salmon","p12")
autosomes <- paste0("chr",1:19)
seed <- 86719L
n_boot <- 1000L
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,name),na = "",num_threads = 1)
  cat(name,nrow(x),"rows\n")
}
normal <- read.delim(file.path(reference,"sepp_normal_development.tsv.gz"))
stopifnot(!anyDuplicated(normal[c("gid","contrast")]))
effects <- bap1_measurements()
write_tsv(effects,"bap1_three_measurements.tsv.gz")

# 14f.1  Inspect one age transition and the two Bap1 measurements
# Sepp effects use the second state or age minus the first (15b). Negative
# correlations indicate opposition to this transition in the Bap1 mutant.
transition <- filter(normal,contrast == "P14_defined_vs_diff2")
example <- inner_join(filter(effects,stage == "p12",chrom %in% autosomes,biotype == "protein_coding",
                             baseline >= 10,is.finite(bap1)),
                      filter(transition,low_cpm >= 1,high_cpm >= 1),by = "gid",relationship = "one-to-one")
print(filter(example,symbol %in% c("Gabra6","Etv1","Grin2c","Eomes")) %>%
        select(gid,symbol,low_cpm,high_cpm,logFC,bap1))
cat("Early association",cor(example$logFC,example$bap1),"over",nrow(example),"genes\n")

# 14f.2  Resample 5 Mb blocks, preserving the original stream across fits
# R defines the blocks, constructs counts and moments and computes the
# quantiles. Only the random integers use the NumPy PCG64 implementation.
np <- reticulate::import("numpy",convert = FALSE)
stream <- np$random$default_rng(seed)
block_interval <- function(genes) {
  x <- genes$logFC
  y <- genes$bap1
  blocks <- sort(unique(genes$block),method = "radix")
  labels <- match(genes$block,blocks)
  size <- length(blocks)
  moments <- rowsum(cbind(n = 1,x,y,xx = x^2,yy = y^2,xy = x*y),labels)
  draws <- matrix(as.integer(reticulate::py_to_r(stream$integers(
    0L,as.integer(size),size = as.integer(n_boot*size))))+1L,nrow = size)
  weights <- apply(draws,2,tabulate,nbins = size)
  sums <- crossprod(weights,moments)
  covariance <- sums[,"xy"] - sums[,"x"] * sums[,"y"] / sums[,"n"]
  variance_x <- sums[,"xx"] - sums[,"x"]^2 / sums[,"n"]
  variance_y <- sums[,"yy"] - sums[,"y"]^2 / sums[,"n"]
  r <- covariance / sqrt(variance_x * variance_y)
  slope <- covariance / variance_x
  list(pearson = unname(quantile(r,c(.025,.975))),slope = unname(quantile(slope,c(.025,.975))),
       assignment = list(blocks = blocks,genes = genes$gid,block_index = labels,weights = weights))
}
correlations <- directions <- draws <- list()
for (age in stages) {
  population <- filter(effects,stage == age, chrom %in% autosomes, is.finite(bap1),biotype == "protein_coding")
  for (name in sort(unique(normal$contrast),method = "radix")) {
    joint <- inner_join(population,filter(normal,contrast == name),by = "gid",relationship = "one-to-one")
    for (cutoff in c(10,50)) for (cpm in c(0,1)) {
      data <- filter(joint,baseline >= cutoff,low_cpm >= cpm,high_cpm >= cpm)
      interval <- block_interval(data)
      draws[[paste(age,name,cutoff,cpm)]] <- interval$assignment
      correlations[[length(correlations)+1L]] <- data.frame(
        stage = age,contrast = name,min_bap1_ctrl = cutoff,min_cpm_both = cpm,n = nrow(data),
        pearson = cor(data$logFC,data$bap1),pearson_low = interval$pearson[1],pearson_high = interval$pearson[2],
        spearman = cor(data$logFC,data$bap1,method = "spearman"),slope = cov(data$logFC,data$bap1) / var(data$logFC),
        slope_low = interval$slope[1],slope_high = interval$slope[2])
      for (direction in c("gain","loss")) {
        # Positive signed values here denote attenuation of the normal change.
        change <- if (direction == "gain") data$bap1[data$logFC >= .585] else data$bap1[data$logFC <= -.585]
        opposing <- if (direction == "gain") -change else change
        directions[[length(directions)+1L]] <- data.frame(stage = age,contrast = name,direction,
          min_bap1_ctrl = cutoff,min_cpm_both = cpm,n = length(change),n_opposite = sum(opposing > 0),
          n_same = sum(opposing < 0),n_opposite_large = sum(opposing >= .25),n_same_large = sum(opposing <= -.25),
          n_nearzero = sum(abs(opposing) < .1),mean_bap1 = mean(change),median_bap1 = median(change))
      }
    }
  }
  cat(age,length(correlations),"cumulative fits\n")
}
write_tsv(bind_rows(correlations),"sepp_bap1_correlations.tsv")
write_tsv(bind_rows(directions),"sepp_bap1_directions.tsv")
saveRDS(draws,file.path(out,"sepp_bap1_block_weights.rds"))

# 14f.3  Reconstruct the historical M10 panel model
# The paired fits below use exactly the same complete cases. The later
# specificity comparison includes the corrected assignments too.
published <- read.delim(file.path(out,"published_gene_sets.tsv"),na.strings = c("","NA"))
covariates <- normal %>% filter(contrast %in% state_features) %>% select(gid,contrast,logFC) %>%
  tidyr::pivot_wider(names_from = contrast,values_from = logFC) %>% filter(complete.cases(.))
estimates <- list()
for (age in stages) {
  eligible <- effects %>%
    filter(stage == age,chrom %in% autosomes,is.finite(bap1),biotype == "protein_coding",baseline >= 10) %>%
    inner_join(covariates,by = "gid",relationship = "one-to-one")
  for (panel_name in unique(published$panel)) for (side in c("loss","gain")) {
    panel <- filter(published,panel == panel_name)
    opposite <- panel$gid[panel$direction == if (side == "gain") "loss" else "gain"]
    wanted <- panel$gid[panel$direction == side]
    data <- filter(eligible,!gid %in% opposite)
    selected <- data$gid %in% wanted
    if (sum(selected) < 5L) next
    basic <- cbind(const = 1,selected = as.integer(selected),adjustment_bins(data))
    full <- cbind(basic,as.matrix(data[state_features]))
    prefix <- data.frame(stage = age,panel = panel_name,direction = side,
                         n_selected = sum(selected),n_other = sum(!selected))
    for (model in c("baseline_length","plus_normal_states")) {
      X <- if (model == "baseline_length") basic else full
      fit <- block_lm(data$bap1,X,data$block)
      coefficient <- fit$terms["selected", ]
      estimates[[length(estimates)+1L]] <- data.frame(prefix,model,
        selected_minus_other = coefficient$estimate,ci_low = coefficient$low,ci_high = coefficient$high,r2 = fit$r2)
    }
    # The original mixed table uses selected_minus_other for the individual
    # group mean in these six descriptive rows. Read the model label first.
    for (feature in state_features) for (group in c("selected","other")) {
      use <- if (group == "selected") selected else !selected
      estimates[[length(estimates)+1L]] <- data.frame(prefix,model = paste0(feature,":",group),
        selected_minus_other = mean(data[[feature]][use]),ci_low = NA_real_,ci_high = NA_real_,r2 = NA_real_)
    }
  }
}
write_tsv(bind_rows(estimates),"sepp_adjusted_published_sets.tsv")

# 14f.4  Keep every normal transition for the original candidate list
# Reuse the names from the 14c panel, with no threshold on either effect.
candidates <- read.delim(file.path(out,"candidate_selected_effects.tsv"),na.strings = c("","NA"))
candidate_table <- effects %>% filter(symbol %in% candidates$symbol) %>%
  left_join(normal,by = "gid",relationship = "many-to-many")
write_tsv(candidate_table,"sepp_bap1_candidates.tsv")
