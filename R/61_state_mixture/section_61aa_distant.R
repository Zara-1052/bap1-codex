# 61_state_mixture/section_61aa_distant.R
# Can seven distant age contrasts fit the same normal shift as the other 47 marker ratios?
# Unit: an age-specific pair of weighted groups outside all nominated regions.
# Inputs: 61w,y selected sites and weights, 61i measurements and 61t ratio constraints.
# Outputs: 61_state_mixture/tables/distant.tsv, distant_ratios.tsv.gz, distant_outer.tsv.gz, distant_profiles.rds.
# Working directory: research/R
# Rscript 61_state_mixture/section_61aa_distant.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
source("61_state_mixture/age_markers.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/paired_constraints.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
elements <- readRDS(file.path(out,"elements.rds"))
anchor <- eligible_sites(elements,"main")$anchor
raw <- relative_signal(bulk_counts(),anchor)
age <- read.delim(file.path(out,"age_markers.tsv.gz"))
older <- readRDS(file.path(out,"age_weights.rds"))
direct <- read.delim(file.path(out,"age_direct.tsv.gz"))
younger <- readRDS(file.path(out,"age_direct_weights.rds"))
data.table::setDTthreads(1L)

# 1. The five conditional comparisons against P63 and the two direct
# age contrasts use different selections. Restore the exact ordered weights.
distant_groups <- function(arm) {
  conditional <- subset(age,train==arm & assay=="end" & method=="conditional" &
                        bulk_test=="all" & subset=="all")
  within <- subset(direct,train==arm & assay=="end" & rule=="main" & bulk_test=="all" & region=="main")
  groups <- list()
  for (name in names(age_states)) {
    id <- conditional$fit[conditional$step==name]
    stopifnot(length(id)==1L)
    set <- older[[id]]
    groups[[name]] <- list(i=set$a,j=set$b,wi=set$wa,wj=set$wb)
  }
  for (name in c("P04P07diff","P04P07mat")) {
    id <- within$fit_id[within$group==name]
    stopifnot(length(id)==1L)
    groups[[paste0("direct_",name)]] <- younger[[id]]
  }
  groups
}

# 2. Use only the opposite atlas series for the normal activity profiles.
# Measure the bulk outcomes directly from the frozen weights and counts.
distant_profiles <- function(arm,classes) {
  spec <- specification(train=arm)
  record <- model_panels(inputs,spec)
  profile <- as.matrix(record$d[classes])
  lab <- record$v
  normal <- readRDS(file.path(out,paste0("profiles_",spec$reference,".rds")))
  scaled <- cbind(relative_signal(normal,anchor),uniform=1)
  groups <- distant_groups(arm)
  pairs <- list()
  for (name in names(groups)) {
    sets <- groups[[name]]
    a <- sets$i+1L
    b <- sets$j+1L
    stopifnot(all(anchor[c(a,b)]),abs(sum(sets$wi)-1)<1e-10,abs(sum(sets$wj)-1)<1e-10)
    labels <- paste0("age/",name,c("_A","_B"))
    levels <- rbind(weighted_profile(sets$wi,scaled[a,classes]),weighted_profile(sets$wj,scaled[b,classes]))
    signals <- rbind(weighted_signal(sets$wi,raw[a,]),weighted_signal(sets$wj,raw[b,]))
    rownames(levels) <- rownames(signals) <- labels
    profile <- rbind(profile,levels)
    lab <- rbind(lab,signals)
    pairs[[name]] <- labels
  }
  list(profile=profile,lab=lab,pairs=unname(pairs))
}

# 3. Test the seven new ratios alone, then together with all quantitative
# distant comparisons. Retain the outer solution even if its rank exceeds one.
results <- terms <- observations <- solutions <- saved <- list()
for (arm in c("F","M")) for (kind in c("states","fine_bg")) {
  classes <- model_states(kind)
  data <- distant_profiles(arm,classes)
  saved[[paste(arm,kind,sep="/")]] <- data
  sets <- list(new=data$pairs,distant=c(marker_ratios(),data$pairs))
  for (origin in c("free","dominant")) for (scope in names(sets)) {
    design <- paired_design(data,sets[[scope]])
    fit <- solve_pairs(data,design,classes,origin,"simultaneous")
    meta <- data.frame(train=arm,test=held_out[arm],classes=kind,origin=origin,scope=scope,row.names=NULL)
    k <- length(results)+1L
    results[[k]] <- data.frame(meta,fit$summary)
    if (nrow(fit$proof)) terms[[length(terms)+1L]] <- data.frame(meta,fit$proof,row.names=NULL)
    observations[[k]] <- data.frame(fit$observations,meta,row.names=NULL)
    solutions[[k]] <- data.frame(meta,fit$outer,row.names=NULL)
  }
}
results <- do.call(rbind,results)
print(results[c("train","classes","origin","scope","n_ratios","compatible_outer","rank")])
write_precise(results,file.path(out,"distant.tsv"))
if (length(terms)) write_precise(do.call(rbind,terms),file.path(out,"distant_proof.tsv.gz"))
write_precise(do.call(rbind,observations),file.path(out,"distant_ratios.tsv.gz"))
write_precise(do.call(rbind,solutions),file.path(out,"distant_outer.tsv.gz"))
saveRDS(saved,file.path(out,"distant_profiles.rds"))
cat(nrow(results),"distant tests,",length(terms),"positive certificates. Saved to",out,"\n")
