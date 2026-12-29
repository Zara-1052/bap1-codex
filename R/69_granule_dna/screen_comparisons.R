# 69_granule_dna/screen_comparisons.R
# Keep one set of matched genomic deletions per estimate. The worked
# examples in 69gd07–09 establish the three distinct response measures.
source("69_granule_dna/strand_estimators.R")
source("69_granule_dna/endpoint_counts.R")

# Include even a failed site-count decision in the coverage table. The
# smallest deletion sample excludes the most heavily represented autosome.
screen_support <- function(sites,ids,tag,minimum) {
  chr <- sites$id$chrom[ids]
  genomic <- chr*1e9+sites$id$window[ids]
  smallest <- length(ids)-max(tabulate(chr,nbins=19L))
  windows <- if (length(ids)) 1L+sum(diff(genomic)>0) else 0L
  data.frame(tag,n=length(ids),windows,lowest=smallest,minimum,ordered_sha=rows_sha(ids))
}

# Each response has P7, P21 and a direct change at fixed positions.
# The first numeric column is the estimate with every chromosome present.
age_table <- function(tag,responses) {
  values <- t(do.call(cbind,lapply(responses,age_changes)))
  if (any(!is.finite(values)) || max(abs(values))>=1e5) {
    print(tag)
    stop("Missing or unbounded age comparison")
  }
  stopifnot(identical(colnames(values),c("full",autosomes)))
  data.frame(tag,endpoint=rep(names(responses),each=3L),stage=rep(c("P7","P21","change"),
             times=length(responses)),values,row.names=NULL,check.names=FALSE)
}

# Reference coverage and the two strand-pooled BS measurements are
# always required. H is estimable only when both oxidized assays enter.
merged_screen <- function(sites,measure,membership,base,scope) {
  tag <- data.frame(base,coverage=scope,method="merged",assay="T")
  ids <- which(membership & measure$minimum[[scope]]>=1L & sites$reference_ok)
  coverage <- screen_support(sites,ids,tag,100L)
  if (coverage$lowest<coverage$minimum) return(list(coverage=coverage))
  estimates <- merged_estimates(sites,measure,ids,scope)
  values <- lapply(names(estimates),function(mark) {
    tag$assay <- mark
    age_table(tag,estimates[[mark]])
  })
  list(coverage=coverage,values=do.call(rbind,values))
}

# The main series tests all seven groups. Technical checks retain
# score models in KR and Ac but limit oriented gaps to gains and losses.
strand_tests <- function(group,mode) {
  if (group %in% c("gain","loss")) {
    if (mode=="main") c("aligned","opposed","strong","shifted") else c("aligned","strong")
  } else if (mode=="main") "strong" else character()
}

# First require a supported continuous fit. Only then test the narrowed
# sign-defined subsets. Raw changes need 100 sites per deletion, the
# seven-column regression needs 200. Do not discard unreported screens.
strand_screen <- function(sites,measure,membership,base,plan) {
  tag <- data.frame(base,coverage=plan$coverage,method="score",assay=plan$assay)
  valid <- membership & measure$minimum[[plan$depth]]>=plan$cutoff
  ids <- which(valid)
  support <- screen_support(sites,ids,tag,200L)
  if (support$lowest<support$minimum) return(list(coverage=support))
  profile <- measure$profile[[plan$assay]]
  chr <- sites$id$chrom[ids]
  plus <- profile[ids,,"plus"]
  minus <- profile[ids,,"minus"]
  fit <- strand_regression(chr,sites$design[ids,],plus-minus,
                           check=base$group=="gain" && base$split=="11")
  responses <- fit$estimates
  responses$mean <- site_means(chr,(plus+minus)/2)
  estimates <- list(score=age_table(tag,responses))
  eligibility <- list(score=support)
  for (method in strand_tests(base$group,base$mode)) {
    tag$method <- method
    direction <- sites$sign[[method]]
    i <- which(valid & direction!=0L)
    row <- screen_support(sites,i,tag,100L)
    eligibility[[method]] <- row
    if (row$lowest<row$minimum) next
    rates <- oriented_rates(profile,i,direction)
    gaps <- gap_estimates(sites$id$chrom[i],rates,odds=plan$assay!="H")
    estimates[[method]] <- age_table(tag,gaps)
  }
  list(coverage=do.call(rbind,eligibility),values=do.call(rbind,estimates),moments=fit$crossproducts)
}

# Paired requires both strands within one assay at both ages. Same
# requires both strands at both ages for both assays. Depth three was
# added only for the full primary series. The shorter technical subsets
# had no joint-chemistry comparison in this analysis.
chemistry_comparisons <- function(phase,mode) {
  tests <- data.frame(assay=c("T","M","T","M","H"),scope=c("paired","paired","same","same","same"),
                      depth=c("BS","OxBS","both","both","both"))
  if (phase!="all" && mode!="main") tests <- tests[tests$scope=="paired",]
  cutoffs <- if (phase=="all" && mode=="main") c(1L,3L) else 1L
  plans <- do.call(rbind,lapply(cutoffs,function(cutoff) data.frame(tests,cutoff)))
  plans$coverage <- paste0(plans$scope,plans$cutoff)
  plans
}

# Analyze one arm of a specified screen. Keep all calculations by
# omission so a new contrast can use their shared genomic variation.
compare_group <- function(sites,measure,membership,base,plans) {
  merged <- lapply(c("any","T_only"),function(scope)
    merged_screen(sites,measure,membership,base,scope))
  paired <- lapply(seq_len(nrow(plans)),function(i)
    strand_screen(sites,measure,membership,base,plans[i,]))
  results <- c(merged,paired)
  moments <- lapply(paired,"[[","moments")
  list(coverage=dplyr::bind_rows(lapply(results,"[[","coverage")),
       values=dplyr::bind_rows(lapply(results,"[[","values")),
       moments=Filter(Negate(is.null),moments))
}
