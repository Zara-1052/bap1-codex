# 69_granule_dna/age_series.R
# The observed difference between two age changes is a post hoc test
# on shared sites. Preserve all within-study comparisons separately.
source("45_acquisition/genomic_intervals.R")
age_effects <- c("Laas_P7","Laas_P21","evoC_P12","evoC_adult","Laas_age","evoC_age",
                 "age_difference","adult_mutant","adult_effect")
age_forms <- c("T","M","H","untyped","M_minus_H")
assignment_ids <- c("11","12","21","22")

# For label 12, P12 suffix 1 and adult batch 2 defined the normal
# control screen. Evaluate the opposite suffix and batch in both sexes.
held_out_pools <- function(libraries,screen) {
  early <- 3L-as.integer(substring(screen,1L,1L))
  adult <- 3L-as.integer(substring(screen,2L,2L))
  young <- libraries$stage=="P12" & endsWith(libraries$sample_id,paste0("-",early))
  older <- libraries$stage=="adult" & libraries$batch==adult
  control <- libraries$condition=="control"
  roles <- list(early=which(young & control),adult=which(older & control),mutant=which(older & !control))
  for (ids in roles) stopifnot(length(ids)==2L,setequal(libraries$sex[ids],c("female","male")))
  roles
}

# Form nine paired outcomes at each position before subtracting the
# two strand rates. Each of the two local pools gets half the weight.
shared_outcomes <- function(data,screen,ids) {
  pools <- held_out_pools(data$libraries,screen)
  pool_mean <- function(j) (data$local[ids,j[1],,]+data$local[ids,j[2],,])/2
  p7 <- data$external[ids,"P7",,]
  p21 <- data$external[ids,"P21",,]
  p12 <- pool_mean(pools$early)
  adult <- pool_mean(pools$adult)
  mutant <- pool_mean(pools$mutant)
  observations <- list(Laas_P7=p7,Laas_P21=p21,evoC_P12=p12,evoC_adult=adult,
      Laas_age=p21-p7,evoC_age=adult-p12,age_difference=p21-p7-adult+p12,
      adult_mutant=mutant,adult_effect=mutant-adult)
  stopifnot(identical(names(observations),age_effects))
  result <- array(NA_real_,c(length(ids),9L,5L),dimnames=list(NULL,age_effects,age_forms))
  for (effect in age_effects) {
    level <- observations[[effect]]
    gap <- level[,"plus",]-level[,"minus",]
    result[,effect,1:4] <- gap
    result[,effect,"M_minus_H"] <- gap[,"M"]-gap[,"H"]
  }
  stopifnot(all(is.finite(result)),max(abs(result[,,"T"]-result[,,"M"]-result[,,"H"]-
                                           result[,,"untyped"]))<1e-10)
  result
}

# Fit 45 responses on the identical rows. The original analysis refit
# each deletion directly. The separate 69at review uses cross-products.
fit_shared_ages <- function(x,obs,chr,rule) {
  y <- matrix(obs,nrow=length(chr))
  result <- array(NA_real_,c(20L,9L,5L),dimnames=list(c("full",autosomes),age_effects,age_forms))
  for (omit in 0:19) {
    keep <- chr!=omit
    design <- x[keep,,drop=FALSE]
    values <- y[keep,,drop=FALSE]
    if (rule=="slope") {
      fit <- lm.fit(design,values)
      stopifnot(fit$rank==7L,kappa(design,exact=TRUE)<100)
      result[omit+1L,,] <- fit$coefficients["A",]
    } else {
      stopifnot(rule %in% c("strong","aligned"))
      result[omit+1L,,] <- colMeans(sign(design[,"A"])*values)
    }
  }
  stopifnot(max(abs(result[,"Laas_age",]-result[,"evoC_age",]-result[,"age_difference",]))<1e-8,
            max(abs(result[,,"T"]-result[,,"M"]-result[,,"H"]-result[,,"untyped"]))<1e-8)
  result
}

# Preserve four screen estimates, averaging matched deletions before
# calculating the interval. Columns are ordered by effect, then channel.
shared_interval <- function(fits) {
  stopifnot(identical(names(fits),assignment_ids))
  matrices <- lapply(fits,function(a) matrix(aperm(a,c(1,3,2)),nrow=20L))
  avg <- Reduce("+",matrices)/4
  colnames(avg) <- rep(age_forms,times=length(age_effects))
  ci <- genomic_interval(avg)
  separate <- vapply(matrices,function(m) as.numeric(m[1,]),numeric(ncol(avg)))
  colnames(separate) <- paste0("s",assignment_ids)
  data.frame(effect=rep(age_effects,each=length(age_forms)),field=ci$measure,
             estimate=ci$value,lo=ci$lo,hi=ci$hi,separate)
}
