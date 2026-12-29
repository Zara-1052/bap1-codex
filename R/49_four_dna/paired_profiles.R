# 49_four_dna/paired_profiles.R
# Reuse the arm means from 48. The weights are now fitted to one control
# half and evaluated with the other. One set applies to all compared regions.
source("48_inside_genes/four_profiles.R")
source("49_four_dna/site_sets.R")
contrasts49 <- rbind(four_tests[1:4, ],
     discordant=c(0,1,-1,0),concordant=c(-1,0,0,1),
     K=c(-.5,.5,-.5,.5),me1=c(-.5,-.5,.5,.5),interaction=c(1,-1,-1,1))
old_names <- setNames(rownames(four_tests)[c(1:5,8,6,7,9)],rownames(contrasts49))
stopifnot(all(contrasts49==four_tests[old_names, ]))
stages49 <- c("P12","adult","interaction","P12_ctrl","adult_ctrl")
read_population <- function(name,tables=Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables"))
  readRDS(file.path(tables,"cohorts",paste0(name,".rds")))

# Return training half 1, then half 2. The frozen analysis subsets the
# weights from the original panel without a new fit.
test_weights <- function(analysis,model,sites,policy="all",directory=file.path(Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables"),"fits")) {
  if (model=="frozen") return(rep(list(as.matrix(sites[four_arms])),2))
  path <- file.path(directory,paste0(analysis,"_",model,"_weights.rds"))
  x <- readRDS(path)
  lapply(1:2,function(j) {
    train <- if (model=="original") 1L else j
    use <- x[x$policy==policy & x$train==train, ]
    i <- match(sites$landmark,use$landmark)
    stopifnot(!anyNA(i),!anyDuplicated(i),nrow(use)==length(i))
    w <- as.matrix(use[i,four_arms])
    stopifnot(max(abs(colSums(w)-1))<1e-10,min(w)>=0)
    w
  })
}

# Compute chromosome omissions and contrasts between regions at identical
# sites. Return individual arm means as well as contrasts for each pool.
matched_profiles <- function(sites,dna,weights) {
  typed <- typed_support(dna)
  profile <- lapply(dna,arm_profiles,w=weights,chrom=sites$chrom,typed=typed)
  maps <- lapply(profile,arm_difference,tests=contrasts49)
  for (name in setdiff(names(dna),"window")) if ("window" %in% names(dna))
    maps[[paste0(name,"_minus_window")]] <- maps[[name]]-maps$window
  if (all(c("distant_body","tile") %in% names(dna)))
    maps$distant_body_minus_tile <- maps$distant_body-maps$tile
  list(arms=profile,contrasts=maps,typed=typed)
}
profile_effects <- function(maps,header) {
  dplyr::bind_rows(lapply(names(maps),function(band) {
    x <- maps[[band]]
    stopifnot(max(abs(x[,"discordant",, ]-x[,"K",, ]+x[,"me1",, ]))<1e-10)
    estimates <- age_effects(x,stages49,include_drop=TRUE)
    data.frame(header,band,estimates)
  }))
}
# Subsetting original weights can change arm mass. Record it before
# renormalizing, separately for both training halves.
profile_support <- function(sites,dna,weights,header) {
  counts <- setNames(lapply(names(dna),function(b) sum(sites[[paste0("n_",b)]])),names(dna))
  dplyr::bind_rows(lapply(1:2,function(train) {
    w <- weights[[train]]
    normalized <- sweep(w,2,colSums(w),"/")
    data.frame(header,train,arm=four_arms,mass=colSums(w),positive=colSums(w>0),
               ess=1/colSums(normalized^2),max_weight=apply(normalized,2,max),counts,row.names=NULL)
  }))
}
restrict_population <- function(group,weights,keep) {
  list(sites=group$sites[keep, ],dna=lapply(group$dna,function(z)
     lapply(z,function(a) a[keep,,drop=FALSE])),weights=lapply(weights,function(w) w[keep,,drop=FALSE]))
}
