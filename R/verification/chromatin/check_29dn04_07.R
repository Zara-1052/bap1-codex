source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_dna_counts/tables"
# Independently reconstruct the center and side memberships from the
# archived fixed weights and eligibility under each real-data policy.
reference_data <- old("quant_regions_effects.tsv.gz")
support <- new("support.tsv")
windows <- new("windows.tsv.gz")
center <- readRDS(file.path(out,"fixed_center_weights.rds"))
flank <- readRDS(file.path(out,"fixed_side_weights.rds"))
filtration <- readRDS(file.path(out,"retained_weights.rds"))
counts <- new("regional_support.tsv.gz")
rows <- list(timing=old("timing_weights.tsv.gz")[population=="primary" & rule=="base",.(landmark,upper,lower)],
     joint_five=old("joint_weights_all.tsv.gz")[test=="combined" & mode=="loc",.(landmark,upper=w_high,lower=w_low)])
six <- old("six_weights.tsv.gz")[scope=="all"]
for (k in c("k36me2_balanced","joint_all6_reestimated")) {
  rows[[k]] <- six[contrast==k,.(landmark,upper=high,lower=low)]
}
previous <- rbind(
   old("side_weights.tsv.gz")[driver=="k36me2" & model=="local" & frac==.25,
        .(scope="complete",region,landmark,left,right)],
   old("side_refit_weights.tsv.gz")[scope %in% c("nonoverlap","within_gene"),
        .(scope,region,landmark,left,right)],
   old("side_adjusted_weights.tsv.gz")[scope %in% c("b1","b2","full","full_B2","no_pair1"),
        .(scope,region,landmark,left,right)])
stopifnot(!anyDuplicated(previous,by=c("scope","region","landmark")))
aligned <- function(data,ids,fields) {
  stopifnot(!anyDuplicated(data$landmark),!anyDuplicated(ids),all(data$landmark %in% ids))
  m <- as.matrix(data[match(ids,landmark),..fields])
  m[is.na(m)] <- 0
  m
}
key <- new("flank_draw_keys.tsv")
matrices <- readRDS(file.path(out,"flank_chromosomes.rds"))
central <- readRDS(file.path(out,"central_chromosomes.rds"))
weights <- list()
for (i in seq_len(nrow(support))) {
  config <- support[i]
  all <- counts[mode==config$mode]
  result <- filtration[[config$label]]
  if (config$region=="center") {
    ids <- rows$timing$landmark
    initial <- aligned(rows[[config$group]],ids,c("upper","lower"))
    actual <- center[[config$group]]
    fit <- windows[region=="center"][match(ids,landmark)]
    eligible <- all$ncg[fit$index]>0
    intended <- sweep(initial*eligible,2L,colSums(initial*eligible),"/")
    chromosomes <- fit$chrom
    sampled <- central$weights
  } else {
    group_key <- paste(config$group,config$region,sep=".")
    side <- flank$rows[[config$region]]
    ids <- side$landmark
    initial <- aligned(previous[scope==config$group & region==config$region],ids,c("left","right"))
    actual <- flank$mass[[group_key]]
    eligible <- rowSums(initial)>0 & pmin(all$ncg[side$left],all$ncg[side$right])>=config$min_cg
    intended <- initial[eligible,]/sum(initial[eligible,])
    chromosomes <- side$chrom[eligible]
    sampled <- matrices[[key[label==config$label,draw_key]]]
  }
  stopifnot(identical(rownames(actual),ids),all((initial>0)==(actual>0)),all(eligible==result$keep),
       all((intended>0)==(result$w>0)),identical(sort(unique(chromosomes),method="radix"),colnames(sampled)),
       nrow(sampled)==3000L,all(rowSums(sampled)==ncol(sampled)))
  weights[[i]] <- data.table(label=config$label,before=sum(initial>0),after=sum(intended>0),
                initial_error=max(abs(initial-actual)),weight_error=max(abs(intended-result$w)))
}
weights <- rbindlist(weights)
print(weights[,.(n=.N,assigned=sum(before),retained=sum(after),largest_before=max(initial_error),
                  largest_after=max(weight_error))])
write_precise(weights,"verification/chromatin/fields/29dn04_weight_check.tsv")
# Each upstream overlap solver and decimal storage step was checked
# separately. For weighted means and indices take 2e-9 absolute plus
# 2e-10 relative to accommodate propagated summation and t-quantile
# differences. No changed sign, threshold, denominator or NA is allowed.
stopifnot(max(weights$weight_error)<1e-10,max(weights$initial_error)<1e-10)
keys <- c("mode","group","region","min_cg")
for (kind in c("effects.tsv.gz","samples.tsv.gz","summary.tsv")) {
  file <- paste0("quant_regions_",kind)
  new_results <- new(file)
  expected <- old(file)
  columns <- names(expected)
  by <- c(keys,if ("base" %in% columns) "base",if ("cohort" %in% columns) "cohort" else "sample")
  quantities <- setdiff(columns[vapply(expected,is.numeric,TRUE)],c(by,"n0","n","upper_n","lower_n","n_per_group"))
  signs <- setdiff(quantities,c("ess","support","high_fraction","low_fraction"))
  compare_tables(paste0("29dn_",sub("[.].*","",kind)),new_results[,..columns],expected,by,
            quantities,2e-9,2e-10,thresholds=setNames(rep(list(0),length(signs)),signs))
}
# Previous frozen estimates are independent consistency checks.
effect <- new("quant_regions_effects.tsv.gz")
previous <- record("29_sides/tables","side_dna_resampled_adjusted.tsv.gz")[assign==where]
setnames(previous,"assign","region")
test <- effect[mode=="legacy" & region!="center"]
target <- merge(test,previous,by=c("group","region","min_cg","base","cohort"))
stopifnot(nrow(target)==nrow(test),nrow(test)==540L)
for (k in c("estimate","low","high","chr_low","chr_high","support")) {
  delta <- abs(target[[paste0(k,".x")]]-target[[paste0(k,".y")]])
  cat(k,max(delta,na.rm=TRUE),"\n")
  stopifnot(max(delta,na.rm=TRUE)<2e-6)
}
anchor <- record("29_joint/tables","joint_effects_all.tsv.gz")[test=="combined" & mode=="loc"]
for (mark in c("mc","hmc","sum")) {
  point <- effect[mode=="legacy" & region=="center" & group=="joint_five" & base==mark & cohort=="adult",estimate]
  prior <- anchor[feature==paste0(mark,"_d"),difference]
  stopifnot(length(prior)==1L,abs(point-100*prior)<1e-5)
}
by_batch <- record("29_k36/tables/six","six_cg_by_batch.tsv")[scope=="all"]
for (name in c("k36me2_balanced","joint_all6_reestimated")) {
  for (i in 1:2) {
    old <- by_batch[contrast==name]
    x <- effect[mode=="legacy" & region=="center" & group==name & cohort==paste0("adult_B",i)]
    a <- x[match(old$mark_cg,base),estimate]
    stopifnot(all(abs(a-100*old[[paste0("batch",i)]])<1e-6))
  }
}
cat("All earlier flank, joint and six-pair batch checks passed\n")
