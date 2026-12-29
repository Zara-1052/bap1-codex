# 60_composition/section_60q2_context_matching.R
# Can active and quiet tiles be compared at similar cell-specific CG levels?
# Unit    One eligible 2.5 kb tile in one reference half
# Inputs  60i six-class read profiles and 60q activity, GC and availability
# Outputs 60_composition/transfer/<release>_<half>.rds with all fits, weights and support
# From research/R in mariner_env run   Rscript 60_composition/section_60q2_context_matching.R

source("60_composition/transfer_weights.R")
tables <- "60_composition/tables"
out <- "60_composition/transfer"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
tiles <- readRDS(file.path(tables,"marker_tiles.rds"))
context <- readRDS(file.path(tables,"tile_activity.rds"))
support <- read.delim(file.path(tables,"transfer_eligibility.tsv.gz"))
stopifnot(identical(tiles$chrom,context$chrom),all(tiles$start == context$start),all(tiles$start == support$start),
          identical(tiles$chrom,support$chrom))
tiles$gc <- context$gc
# Optional single-release and single-half rechecks are independent.
kinds <- strsplit(Sys.getenv("ATLAS_CHEMISTRY","sum,mod"),",",fixed = TRUE)[[1]]
halves <- as.integer(strsplit(Sys.getenv("ATLAS_HALVES","0,1"),",",fixed = TRUE)[[1]])
stopifnot(all(kinds %in% c("sum","mod")),all(halves %in% 0:1))
panels <- list(P63 = list(active = context$mature,other = context$quiet),
               P63_strong = list(active = context$strong,other = context$quiet),
               P60_DHS = list(active = context$DHS,other = context$noDHS))

# 60q2.1  Inspect a comparison defined in reference half 0
# Require eight or more reads in each of six classes and shrink each rate
# toward the six-class pooled rate with five pseudo-observations. The main
# marker threshold is a Granule deficit of at least 15 percentage points.
first <- granule_reference(tiles,0L)
eligible <- first$measured & 100*first$difference >= 15 & (context$mature | context$quiet)
print(table(active = context$mature[eligible]))
i <- head(which(eligible))
print(data.frame(tiles[i,c("chrom","start","n","gc")],first$profiles[i, ],difference_pp = 100*first$difference[i]))

# 60q2.2  Hold all biological outcomes out of weight estimation
# Compare alternate activity definitions and marker thresholds separately.
# Retain the opposite-direction screen even when it is small. Keep each
# participating tile index for the complementary reference and lab tests.
for (kind in kinds) {
  available <- support[[paste0("used_",kind)]]
  for (train in halves) {
    reference <- granule_reference(tiles,train)
    degree <- 100*reference$difference
    criteria <- list(greater15 = degree >= 15,greater25 = degree >= 25,variable = degree >= 5,
                     all = degree > -101,opposite = degree <= -15)
    records <- list()
    for (panel in names(panels)) {
      definition <- panels[[panel]]
      for (group in names(criteria)) {
        idx <- which(available & reference$measured & criteria[[group]] & (definition$active | definition$other))
        active <- definition$active[idx]
        header <- data.frame(train,panel,group,active = sum(active),comparison = sum(!active))
        if (min(sum(active),sum(!active)) < 100) {
          records[[length(records)+1L]] <- list(header = header,used = FALSE)
          next
        }
        design <- activity_design(tiles[idx, ],reference$profiles[idx, ],reference$difference[idx])
        fit <- fit_activity(design,active)
        records[[length(records)+1L]] <- list(header = header,used = TRUE,index = idx,active = active,
            weight = colSums(fit$weights),strength = degree[idx],imbalance = fit$imbalance,
            parameters = fit$parameters,iterations = fit$history)
        cat(kind,train,panel,group,sum(active),sum(!active),"tiles,",nrow(fit$history),"iterations, imbalance",
            fit$imbalance,"\n")
      }
    }
    saveRDS(records,file.path(out,paste0(kind,"_",train,".rds")),compress = FALSE)
    cat("Saved",length(records),"training comparisons in",out,"\n")
  }
}
