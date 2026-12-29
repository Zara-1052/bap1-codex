# 61_state_mixture/section_61z_chromosome_refits.R
# Do the matched target and age effects survive reweighting after chromosome removal?
# Unit: one fitted comparison after omitting a chromosome or one RING1B element.
# Inputs: 45u summits, 61a,b,d counts and groups, 61p and 61y reference estimates.
# Outputs: 61_state_mixture/tables/refit*, ring_influence.tsv.gz and refitted weights.
# Working directory: research/R
# Rscript 61_state_mixture/section_61z_chromosome_refits.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
source("61_state_mixture/age_markers.R")
source("61_state_mixture/direct_age.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
mapping <- readRDS(file.path(out,"source_mapping.rds"))
summits <- readRDS("45_acquisition/tables/ring_early_only.rds")
prior <- read.delim(file.path(out,"match_reference.tsv.gz"))
age <- read.delim(file.path(out,"age_direct.tsv.gz"))
ids <- matched_members(panels,"main","11")
anchor <- eligible_sites(elements,"main")$anchor
raw <- bulk_counts()
technical <- sequence_covariates(elements)
profiles <- setNames(lapply(series,function(s)
  relative_signal(readRDS(file.path(out,paste0("profiles_",s,".rds")))[,state_names],anchor)),series)
data.table::setDTthreads(1L)

# 1. Does one summit contribute an outsize share of the weighted count?
# Remove the site's mass, renormalize the other weights and measure the effect.
linked <- subset(mapping,mode=="main" & source=="ring" & kept & split=="11")
stopifnot(!anyDuplicated(linked$cre))
remove_summit <- function(i,w,other,sign,baseline) {
  site <- summits[linked$row[match(i-1L,linked$cre)]+1L,]
  stopifnot(all(site$chrom==elements$chrom[i]))
  contributions <- raw[i,]*w
  total <- colSums(contributions)
  share <- sweep(contributions,2,total,"/")
  rest <- sweep(-contributions,2,total,"+")/(1-w)
  ratio <- sign*log2(sweep(rest,2,other,"/"))
  change <- library_effect(ratio,exact=FALSE)$effect
  data.frame(group=site$group,chrom=site$chrom,center=site$center,nearest=site$nearest_name,
    distal=site$distal,cre_order=elements$order[i],cre_center=elements$center[i],weight=w,without=change,
    change_on_removal=change-baseline,control_share=rowMeans(share[,!mutant]),
    mutant_share=rowMeans(share[,mutant]))
}

# 2. The distant denominator stays fixed. Re-estimate the tilts in the
# remaining population. For the age comparison reselect the tails as well.
summaries <- omissions <- influence <- weights <- list()
for (arm in series) {
  profile <- profiles[[arm]]
  test <- profiles[[held_out[arm]]]
  tests <- primary_pairs[1:3]
  if (arm!="both") tests[[4]] <- c("direct","comparison")
  for (pair in tests) {
    reselection <- pair[1]=="direct"
    if (reselection) {
      baseline <- subset(age,train==arm & region=="main" & group=="P04P07diff" &
                         rule=="main" & assay=="end" & bulk_test=="all")$effect
    } else {
      baseline <- subset(prior,train==arm & group==pair[1] & comparison==pair[2] &
                         assay=="end" & context=="reference" & classes=="states")$effect
    }
    stopifnot(length(baseline)==1L)
    estimates <- numeric()
    for (omitted in c("none",autosomes)) {
      keep <- elements$chrom!=omitted
      if (reselection) {
        early <- age_states$P04P07diff
        late <- "P14diff"
        score <- (profile_mean(profile,early)+.25)/(profile[,late]+.25)
        selected <- age_tails(which(anchor & keep),score)
        i <- selected$i
        j <- selected$j
        fit <- direct_weights(profile,technical,NULL,i,j,early,late)
      } else {
        i <- ids[[pair[1]]]
        j <- ids[[pair[2]]]
        i <- i[keep[i]]
        j <- j[keep[j]]
        fit <- balance_profiles(profile[i,],profile[j,])
      }
      a <- weighted_signal(fit$wa,raw[i,])
      b <- weighted_signal(fit$wb,raw[j,])
      response <- library_effect(log2(a/b))
      normal <- log2(weighted_profile(fit$wa,test[i,])/weighted_profile(fit$wb,test[j,]))
      label <- paste(arm,pair[1],omitted,sep="/")
      weights[[label]] <- list(i=i-1L,j=j-1L,wi=fit$wa,wj=fit$wb)
      if (omitted=="none") {
        stopifnot(abs(response$effect-baseline)<2e-7)
        if (pair[1]=="R_gain") {
          records <- rbind(remove_summit(i,fit$wa,b,1,response$effect),
                           remove_summit(j,fit$wb,a,-1,response$effect))
          influence[[arm]] <- data.frame(records,train=arm)
        }
      } else estimates[omitted] <- response$effect
      omissions[[label]] <- data.frame(arm=arm,group=pair[1],comparison=pair[2],omitted=omitted,
          n_a=length(i),n_b=length(j),response,fit$support,t(normal))
    }
    summaries[[length(summaries)+1L]] <- data.frame(arm=arm,group=pair[1],comparison=pair[2],
      effect=baseline,chromosome_interval(baseline,estimates))
    cat(arm,pair,baseline,"range after refitting",range(estimates),"\n")
  }
}
influence <- do.call(rbind,influence)
print(head(influence[order(-abs(influence$change_on_removal)),]))
write_precise(do.call(rbind,summaries),file.path(out,"refit.tsv"))
write_precise(do.call(rbind,omissions),file.path(out,"refit_omissions.tsv.gz"))
write_precise(influence,file.path(out,"ring_influence.tsv.gz"))
saveRDS(weights,file.path(out,"refit_weights.rds"))
cat("Saved refitted and single-site deletions to",out,"\n")
