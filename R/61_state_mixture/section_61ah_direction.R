# 61_state_mixture/section_61ah_direction.R
# Can replacing P63 granule signal by earlier granule states explain an increasing ratio?
# Unit    A pair of disjoint atlas groups, evaluated in one preparation or normal profile.
# Inputs  61a,b,d elements and counts, 61m additional states and 61ad cell-weighted profiles.
# Outputs 61_state_mixture/tables/opposite*.tsv, opposite_profiles.tsv.gz and marker-only limits.
# From research/R in mariner_env run   Rscript 61_state_mixture/section_61ah_direction.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/ratio_bounds.R")
source("61_state_mixture/cell_profiles.R")
source("61_state_mixture/opposite_groups.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
inputs <- readRDS(file.path(out,"model_inputs.rds"))
extra <- read.delim(file.path(out,"postnatal_extra_profiles.tsv.gz"))
raw <- setNames(lapply(assays,bulk_counts),assays)
donors <- setNames(lapply(series,function(s) readRDS(file.path(out,paste0("profiles_",s,".rds")))),series)
cells <- normal_cell_profiles(out,elements)
tiles <- readRDS("45_acquisition/tables/windows.rds")
data.table::setDTthreads(1L)

# 1. The comparison was selected after seeing the individual ATAC effects.
# The numerator normally loses CG and gains both marks. The denominator
# normally gains CG and loses acetylation. Check a single series first.
example <- opposing_groups(panels)
print(lengths(example))
print(opposing_effect(elements,raw$end,example$LB,example$GA)$summary)
denom <- colMeans(donors$F[elements$clear & elements$away,])
first <- colMeans(donors$F[example$LB,])/denom
second <- colMeans(donors$F[example$GA,])/denom
print(head(normal_direction(first,second),9))

# 2. Repeat with the other control half, stricter site definitions and
# alternative visibility. Removing within-trajectory intersections changes
# membership before either normal or mutant count is read.
results <- libraries <- profiles <- summaries <- omissions <- list()
for (mode in c("main","wide","buffer","partial")) for (code in screens) for (distal in c(FALSE,TRUE)) {
  groups <- opposing_groups(panels,mode,code,distal)
  anchor <- eligible_sites(elements,mode)$anchor
  for (disjoint in c(FALSE,TRUE)) {
    label <- data.frame(mode=mode,split=code,distal=distal,disjoint=disjoint)
    d <- if (disjoint) separate_marks(groups) else groups
    i <- d$LB
    j <- d$GA
    for (rule in assays) {
      effect <- opposing_effect(elements,raw[[rule]],i,j)
      k <- length(results)+1L
      results[[k]] <- data.frame(label,assay=rule,effect$summary)
      libraries[[k]] <- data.frame(label,assay=rule,t(setNames(effect$response,bulk_names)))
    }
    for (sex in series) {
      ref <- donors[[sex]]
      scale <- colMeans(ref[anchor,])
      a <- colMeans(ref[i,])/scale
      b <- colMeans(ref[j,])/scale
      metadata <- data.frame(label,ref=sex,n_a=length(i),n_b=length(j))
      direction <- normal_direction(a,b)
      profiles[[length(profiles)+1L]] <- data.frame(metadata,direction,row.names=NULL)
      summaries[[length(summaries)+1L]] <- data.frame(metadata,direction_summary(direction),
        max_floor50=dominant_limit(a,b,.5),max_floor70=dominant_limit(a,b,.7))

      # 3. If every earlier state lowers A and raises B, an equal-signal
      # exchange lowers A/B for any starting mixture. Check the inequalities
      # on the remaining sites and on per-cell profiles independently.
      if (mode=="main" && code=="11" && !distal && !disjoint) {
        for (chr in autosomes) {
          keep <- elements$chrom!=chr
          baseline <- colMeans(ref[anchor & keep,])
          high <- colMeans(ref[i[keep[i]],])/baseline
          low <- colMeans(ref[j[keep[j]],])/baseline
          omit <- direction_summary(normal_direction(high,low))
          omissions[[length(omissions)+1L]] <- data.frame(metadata,omit=chr,omit)
        }
        if (sex!="both") {
          alt <- cells[[sex]]
          detail <- normal_direction(colMeans(alt[i,]),colMeans(alt[j,]))
          new_label <- metadata
          new_label$ref <- paste0("equal_",sex)
          profiles[[length(profiles)+1L]] <- data.frame(new_label,detail,row.names=NULL)
        }
      }
      if (!disjoint) {
        names <- if (distal) c("LD_both","GD_acloss") else c("L_both","G_acloss")
        lookup <- inputs$reference[[sex]]
        lookup <- lookup[lookup$mode==mode & lookup$split==code,]
        test <- lookup[match(names,lookup$name),]
        stopifnot(max(abs(as.matrix(test[colnames(ref)])-rbind(a,b)))<2e-9)
        other <- extra[extra$ref==sex,]
        other <- other[match(test$panel_id,other$panel_id),grep("^earlier_",names(other)),drop=FALSE]
        extra_a <- c(a["P63mat"],unlist(other[1,],use.names=TRUE))
        extra_b <- c(b["P63mat"],unlist(other[2,],use.names=TRUE))
        additions <- normal_direction(extra_a,extra_b)[-1L,]
        profiles[[length(profiles)+1L]] <- data.frame(metadata,additions,row.names=NULL)
      }
    }
  }
}
write_precise(do.call(rbind,results),file.path(out,"opposite.tsv"))
write_precise(do.call(rbind,libraries),file.path(out,"opposite_libraries.tsv"))
write_precise(do.call(rbind,profiles),file.path(out,"opposite_profiles.tsv.gz"))
write_precise(do.call(rbind,summaries),file.path(out,"opposite_reference.tsv"))
write_precise(do.call(rbind,omissions),file.path(out,"opposite_chromosomes.tsv"))

# 4. The laboratory contrast can also be calculated on the original DNA
# tiles. It includes positions where the atlas offers no normal comparison.
source_sites <- list()
for (code in screens) {
  groups <- source_groups(tiles,"tiles",code)
  for (distal in c(FALSE,TRUE)) for (disjoint in c(FALSE,TRUE)) {
    a <- groups[[if (distal) "LD_both" else "L_both"]]
    b <- groups[[if (distal) "GD_acloss" else "G_acloss"]]
    if (disjoint) {
      a <- a & !tiles$flag_ac_loss
      b <- b & !tiles$flag_both
    }
    for (region in c("tiles","tiles_kb")) for (rule in c("end","mid")) {
      effect <- opposing_effect(tiles,bulk_counts(rule,region),which(a),which(b))
      source_sites[[length(source_sites)+1L]] <- data.frame(split=code,distal=distal,disjoint=disjoint,
        region=region,assay=rule,effect$summary)
    }
  }
}
write_precise(do.call(rbind,source_sites),file.path(out,"opposite_source.tsv"))

# 5. The sign prediction holds other contributions fixed. A more flexible
# marker model may also shift non-granule classes or allow transfer error.
bounds <- list()
for (arm in c("F","M")) for (kind in c("states","fine_bg")) {
  spec <- specification(train=arm,classes=kind)
  d <- model_panels(inputs,spec)$d
  classes <- model_states(kind)
  pair <- as.matrix(d[c("L_both","G_acloss"),classes])
  for (origin in c("free","dominant")) for (pad in c(0,.15)) {
    model <- marker_model(subset(d,kind!="target"),classes,origin,rule="simultaneous")
    A <- coefficients_at(model,pad)
    stopifnot(!is.null(feasible_weights(A,model$control)))
    result <- bound_ratio(A,pair[1,],pair[2,],.005)
    check_mixture(model,result$weights,pad)
    bounds[[length(bounds)+1L]] <- data.frame(train=arm,reference=spec$reference,classes=kind,
      origin=origin,slack=pad,measured=d["L_both","effect"]-d["G_acloss","effect"],
      upper=result$bound,attained=result$attained,n_lp=result$n)
  }
}
bounds <- do.call(rbind,bounds)
print(bounds)
write_precise(bounds,file.path(out,"opposite_bounds.tsv"))
cat("Saved observed and predicted directions to",out,"\n")
