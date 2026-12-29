# 60_composition/section_60q3_context_effects.R
# How much larger is the mutant response at active than quiet granule-marker tiles?
# Unit    A weighted reference class, adult laboratory library or chromosome bootstrap draw
# Inputs  60q,q2 context, adult measurements and learned overlap weights, 60i reference counts
# Outputs 60_composition/tables/transfer_* plus transfer_chromosome_draws.rds
# From research/R in mariner_env run   Rscript 60_composition/section_60q3_context_effects.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/transfer_weights.R")
out <- "60_composition/tables"
tiles <- readRDS(file.path(out,"marker_tiles.rds"))
chemistry <- readRDS(file.path(out,"tile_chemistry.rds"))
meta <- read.delim(file.path(out,"lab_samples.tsv"))
seed <- 557103L
n_boot <- 5000L
np <- reticulate::import("numpy",convert = FALSE)
draws <- array_from_file(np$random$default_rng(seed)$multinomial(19L,np$full(19L,1/19),size = n_boot))
stopifnot(all(rowSums(draws) == 19L),nrow(draws) == n_boot)
saveRDS(draws,file.path(out,"transfer_chromosome_draws.rds"))

# 60q3.1  Resample chromosome contributions at fixed weights
# Renormalize active and comparison weights separately in each draw.
# Genomic intervals and four-pair laboratory intervals describe different variation.
chromosome_interval <- function(chrom,w,change) {
  index <- match(chrom,autosomes)
  total <- function(y) {
    x <- rowsum(y,index)
    complete <- matrix(0,19L,2L)
    complete[as.integer(rownames(x)), ] <- x
    complete
  }
  numerator <- total(t(w)*change)
  denominator <- total(t(w))
  sampled <- (draws %*% numerator)/(draws %*% denominator)
  quantile(sampled[,1]-sampled[,2],c(.025,.975),names = FALSE,type = 7)
}

# 60q3.2  Evaluate the opposite preparation half on those exact tiles
# These refer to read-weighted fractions within each tile. Coverage
# is weighted mass with at least one held-out read in that reference class.
held_out <- function(header,idx,w,train) {
  rows <- lapply(cell_types,function(name) {
    m <- tiles[[paste(name,1L-train,"m",sep = "_")]][idx]
    n <- tiles[[paste(name,1L-train,"n",sep = "_")]][idx]
    observed <- n > 0
    rates <- numeric(length(idx))
    rates[observed] <- 100*m[observed]/n[observed]
    coverage <- as.numeric(w %*% observed)
    value <- as.numeric(w %*% rates)/coverage
    data.frame(header,cell = name,active_pp = value[1],comparison_pp = value[2],disparity = value[1]-value[2],
               coverage_active = coverage[1],coverage_comparison = coverage[2])
  })
  bind_rows(rows)
}
# The same two sets of weights apply to all eight adult lab libraries.
laboratory_contrast <- function(header,idx,w,mark) {
  data <- chemistry[[mark]][idx, ]
  stopifnot(all(is.finite(data)))
  estimate <- w %*% data
  genotype <- estimate[,5:8]-estimate[,1:4]
  paired <- genotype[1, ]-genotype[2, ]
  mean_pp <- mean(paired)
  margin <- qt(.975,3)*sd(paired)/2
  change <- rowMeans(data[,5:8]-data[,1:4])
  interval <- chromosome_interval(tiles$chrom[idx],w,change)
  effect <- data.frame(header,mark,active_ctrl = mean(estimate[1,1:4]),comparison_ctrl = mean(estimate[2,1:4]),
    active_pp = mean(genotype[1, ]),comparison_pp = mean(genotype[2, ]),contrast = mean_pp,
    lo = mean_pp-margin,hi = mean_pp+margin,chr025 = interval[1],chr975 = interval[2])
  library <- data.frame(header,mark,sample = meta$sample_id,active_value = estimate[1, ],comparison_value = estimate[2, ])
  list(effect = effect,library = library)
}

# 60q3.3  Keep the two training directions separate
# Both directions reuse the laboratory libraries. The first release
# separates typed marks, while the second includes untyped modification.
for (kind in c("sum","mod")) {
  estimates <- observed <- intervals <- support <- primary <- list()
  marks <- if (kind == "sum") c("sum","h","m") else "mod"
  for (half in 0:1) {
    fits <- readRDS(file.path("60_composition/transfer",paste0(kind,"_",half,".rds")))
    for (fit in fits) {
      d <- fit$header
      if (!fit$used) {
        support[[length(support)+1L]] <- data.frame(d,used = FALSE)
        next
      }
      i <- fit$index
      w <- rbind(active = fit$weight*fit$active,comparison = fit$weight*(!fit$active))
      stopifnot(all(abs(rowSums(w)-1) < 1e-10),all(w >= 0),all(w[1, ]*w[2, ] == 0))
      effective <- 1/rowSums(w^2)
      degree <- as.numeric(w %*% fit$strength)
      support[[length(support)+1L]] <- data.frame(d,used = TRUE,ess_active = effective[1],
          ess_comparison = effective[2],max_imbalance = fit$imbalance,diff_active = degree[1],
          diff_comparison = degree[2],row.names = NULL)
      observed[[length(observed)+1L]] <- held_out(d,i,w,half)
      if (d$group == "greater15") {
        primary[[length(primary)+1L]] <- data.frame(tiles[i,c("chrom","start","end")],train = half,panel = d$panel,
             positive = fit$active,weight = fit$weight,strength = fit$strength,row.names = NULL)
      }
      for (mark in marks) {
        measured <- laboratory_contrast(d,i,w,mark)
        estimates[[length(estimates)+1L]] <- measured$effect
        intervals[[length(intervals)+1L]] <- measured$library
      }
    }
  }
  effects <- bind_rows(estimates)
  print(filter(effects,mark == kind,group == "greater15"))
  outputs <- list(effects = effects,profiles = bind_rows(observed),libraries = bind_rows(intervals),support = bind_rows(support))
  for (name in names(outputs)) {
    suffix <- if (name == "libraries") ".tsv.gz" else ".tsv"
    readr::write_tsv(outputs[[name]],file.path(out,paste0("transfer_",name,"_",kind,suffix)),num_threads = 1)
  }
  saveRDS(bind_rows(primary),file.path(out,paste0("transfer_tiles_",kind,".rds")))
  cat(kind,nrow(effects),"comparisons saved to",out,"\n")
}
