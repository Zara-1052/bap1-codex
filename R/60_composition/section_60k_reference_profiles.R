# 60_composition/section_60k_reference_profiles.R
# How much of each panel is observed in the reference, and how sensitive is its mean to missing positions?
# Unit    A reference class in a preparation half or the pooled preparations, on one target or marker set
# Inputs  60e read totals, 60f assay values, 60g target weights and 60j marker weights
# Outputs 60_composition/projections/<class>_<release>.rds
# From research/R in mariner_env run   Rscript 60_composition/section_60k_reference_profiles.R

suppressPackageStartupMessages({library(Matrix);library(dplyr)})
source("60_composition/panel_scores.R")
out <- "60_composition/projections"
tables <- "60_composition/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
# Optional class selection limits memory-intensive rechecks to independent rows.
classes <- strsplit(Sys.getenv("ATLAS_CLASSES",paste(categories,collapse = ",")),",",fixed = TRUE)[[1]]
kinds <- strsplit(Sys.getenv("ATLAS_CHEMISTRY","sum,mod"),",",fixed = TRUE)[[1]]
stopifnot(all(classes %in% categories),all(kinds %in% c("sum","mod")))
markers <- read.delim(file.path(tables,"marker_sets.tsv"))
marker_w <- readRDS(file.path(tables,"marker_weights.rds"))
stopifnot(identical(colnames(marker_w),markers$panel))

# 60k.1  Give every measured dyad its pooled reference fraction
# First divide total modified reads by total reads at the dyad. Then
# average dyads with the same locus weights used for the lab. Keep
# unobserved dyads out of both numerator and denominator.
reference_rates <- function(counts,template) {
  has <- counts[,"cov"] > 0
  fraction <- numeric(length(has))
  fraction[has] <- 100*counts[has,"met"]/counts[has,"cov"]
  list(covered = has,fraction = fraction,reads = counts[,"cov"],observed_template = template*has)
}
panel_reference <- function(info,w,rates,type,half,full_template) {
  support <- panel_levels(w,rates$covered)
  if (any(support <= 0)) stop("No observations for ",type," in ",info$panel[which(support <= 0)[1]])
  raw <- panel_levels(w,rates$fraction)/support
  depth <- panel_levels(w,rates$reads)
  observed <- panel_levels(w,rates$observed_template)/support
  # Calibrate by assuming unobserved sites depart from the laboratory
  # template as much as the observed sites do. Raw estimates remain separate.
  data.frame(info,type,half,support,raw,ref_reads = depth,template_observed = observed,
             template_all = full_template,calibrated = raw+full_template-observed,row.names = NULL)
}

# 60k.2  Retain all targets and evaluate a marker only in its held-out half
# The same reference counts supply the raw and calibrated comparisons.
# The two lab releases differ in percentages and in the sites eligible.
for (kind in kinds) {
  file <- if (kind == "sum") "target_sets.tsv" else "target_sets_mod.tsv"
  targets <- read.delim(file.path(tables,file))
  w <- readRDS(file.path(tables,paste0("weights_",kind,".rds")))
  template <- numeric(nrow(w))
  for (i in 1:8) template <- template+read_lab(kind,i)/8
  absent <- !is.finite(template)
  if (any(absent)) {
    stopifnot(all(Matrix::colSums(w[absent, ,drop = FALSE]) == 0),
              all(Matrix::colSums(marker_w[absent, ,drop = FALSE]) == 0))
    template[absent] <- 0
  }
  overall <- panel_levels(w,template)
  overall_markers <- panel_levels(marker_w,template)
  for (name in classes) {
    first <- get_counts(name,0L)
    second <- get_counts(name,1L)
    records <- held <- list()
    for (half in c("pooled","0","1")) {
      counts <- switch(half,pooled = first+second,"0" = first,"1" = second)
      rates <- reference_rates(counts,template)
      records[[half]] <- panel_reference(targets,w,rates,name,half,overall)
      if (half == "pooled") next
      # Marker selection was made in the complementary preparation half.
      train <- 1L-as.integer(half)
      idx <- which(markers$train == train)
      held[[train+1L]] <- panel_reference(markers[idx, ],marker_w[,idx,drop = FALSE],rates,name,
                                        as.integer(half),overall_markers[idx])
    }
    profile <- list(targets = bind_rows(records),markers = bind_rows(held))
    stopifnot(all(profile$markers$train+profile$markers$half == 1L))
    saveRDS(profile,file.path(out,paste0(name,"_",kind,".rds")))
    cat(kind,name,"minimum target support",min(profile$targets$support),
        "median held-out marker support",median(profile$markers$support),"\n")
  }
}
cat("Saved reference estimates for",length(classes),"classes in",out,"\n")
