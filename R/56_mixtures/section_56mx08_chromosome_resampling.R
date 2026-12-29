# 56_mixtures/section_56mx08_chromosome_resampling.R
# Can the span of mature reference classes account for the observed genotype contrast?
# Unit: the difference between two arm means, one per chromosome resample.
# Inputs: 56mx07 amount_sets.rds and 45a pool registry.
# Outputs: 56_mixtures/tables/mature_{observed,contrasts,limits}.tsv.gz,
# bootstrap_weights.rds and primary_draws.tsv.gz.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx08_chromosome_resampling.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/profile_span.R")
sets <- readRDS(file.path(mixture_folder,"amount_sets.rds"))
roster <- read.delim("45_acquisition/tables/libraries.tsv")
np <- reticulate::import("numpy",convert=FALSE)
seed <- 134820L
iterations <- 5000L

# 1. Draw whole chromosomes with replacement. The original calculation
# restarted the same stream at each source half. Use the one shared
# set for both arms, all four selections, the full atlas and both halves.
rng <- np$random$default_rng(seed)
resamples <- array_from_file(rng$multinomial(19L,np$array(rep(1/19,19)),iterations))
stopifnot(nrow(resamples)==iterations,all(rowSums(resamples)==19L))
draws <- rbind(rep(1,19),1-diag(19),resamples)
colnames(draws) <- autosomes
saveRDS(draws,file.path(mixture_folder,"bootstrap_weights.rds"))
print(head(resamples[,1:8]))

# 2. Start with seven cell classes at identical CpGs. Equal weight
# per window is distinct from equal weight per CpG. A positive excess
# means even moving all DNA between the extreme classes is insufficient.
eligible <- Filter(function(z) !is.null(z$sums),sets)
primary <- vapply(eligible,function(z) {
  s <- z$sizes[1,]
  s$profile=="shared7" && s$half=="all" && s$unit=="windows" &&
    s$restriction=="all" && s$design=="separate"
},TRUE)
stopifnot(sum(primary)==1L)
first <- observed_arms(eligible[[which(primary)]],draws,roster)
print(first$observed[,c("split","arm","young_control","young_mutant","adult_control","adult_mutant","adult")])
print(class_excess(first,reference_seven,"cells"))
write_precise(data.frame(index=0:(nrow(draws)-1L),first$differences),file.path(mixture_folder,"primary_draws.tsv.gz"))

# 3. Repeat for every adequately covered profile. Add a normal P12
# reference or the additional whole-tissue measures only when covered.
observed <- contrasts <- limits <- list()
for (i in seq_along(eligible)) {
  data <- eligible[[i]]
  result <- observed_arms(data,draws,roster)
  observed[[i]] <- result$observed
  contrasts[[i]] <- result$contrasts
  reference <- setdiff(colnames(data$sums[[1]]),c("weight",mature_libraries))
  cell <- setdiff(reference,external_controls)
  if (length(cell)<2L) next
  tests <- list(cells=cell,cells_and_P12=c(cell,"young_control"))
  if (all(external_controls %in% reference)) tests$all_measured <- c(reference,"young_control")
  for (name in names(tests))
     limits[[length(limits)+1L]] <- class_excess(result,tests[[name]],name)
}
estimates <- bind_rows(contrasts)
bound <- bind_rows(limits)
print(filter(bound,half=="all",unit=="windows",design=="separate",restriction=="all",
       quantity=="excess",evidence=="cells") %>% select(profile,n_both,n_ac,value,low,high,hi_type,lo_type))
write_precise(bind_rows(observed),file.path(mixture_folder,"mature_observed.tsv.gz"))
write_precise(estimates,file.path(mixture_folder,"mature_contrasts.tsv.gz"))
write_precise(bound,file.path(mixture_folder,"mature_limits.tsv.gz"))
cat(nrow(estimates),"contrasts and",nrow(bound),"bounds in",mixture_folder,"\n")
