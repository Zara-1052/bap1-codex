# shared/identity_effects.R
# Assay-identity sensitivities can leave unequal numbers of mutants and
# controls. The historical balanced contrasts in chapter 20 are unchanged.
source("shared/age_effects.R")
identity_contrast <- function(values,mutant,strata=NULL) {
  values <- as.matrix(values)
  mutant <- as.logical(mutant)
  if (is.null(strata)) strata <- rep(1L,length(mutant))
  stopifnot(nrow(values)==length(mutant),length(strata)==length(mutant),
            !anyNA(strata),!anyNA(mutant),all(is.finite(values)))
  if (all(tapply(2L*mutant-1L,strata,sum)==0))
    return(contrast_libraries(values,mutant,strata))
  # Both libraries in 02d belong to single-collection early comparisons.
  # Keep all controls after excluding one mutant. Use a Welch interval
  # and all permutations with the same number of mutants as observed.
  if (length(unique(strata))!=1L) stop("An unbalanced multi-collection comparison needs its own design")
  a <- values[!mutant, ,drop=FALSE]
  b <- values[mutant, ,drop=FALSE]
  na <- nrow(a)
  nb <- nrow(b)
  stopifnot(min(na,nb)>1L)
  wt <- colMeans(a)
  mut <- colMeans(b)
  shift <- mut-wt
  va <- colSums(sweep(a,2,wt)^2)/(na*(na-1))
  vb <- colSums(sweep(b,2,mut)^2)/(nb*(nb-1))
  df <- (va+vb)^2/(va^2/(na-1)+vb^2/(nb-1))
  estimates <- effect_interval(shift,sqrt(va+vb),df)
  choices <- combn(seq_len(nrow(values)),nb)
  assignments <- matrix(FALSE,nrow(values),ncol(choices))
  assignments[cbind(as.vector(choices),rep(seq_len(ncol(choices)),each=nb))] <- TRUE
  contrasts <- crossprod(assignments/nb-(!assignments)/na,values)
  fraction <- colMeans(sweep(abs(contrasts),2,abs(shift)-1e-10,">="))
  estimates[,c("n_ctrl","n_mut","wt","mut","min_pair","max_pair","n_perm","p_perm") :=
             list(na,nb,wt,mut,apply(b,2,min)-apply(a,2,max),
                  apply(b,2,max)-apply(a,2,min),ncol(choices),fraction)]
  estimates[]
}
identity_track_effects <- function(values,tracks) {
  stopifnot(identical(rownames(values),tracks$track))
  sets <- split(seq_len(nrow(tracks)),tracks$mark)
  dplyr::bind_rows(lapply(sets,function(i) {
    stages <- split(i,tracks$stage[i])
    estimates <- lapply(stages,function(j) identity_contrast(values[j, ,drop=FALSE],
                 tracks$condition[j]=="mut",tracks$batch[j]))
    if ("adult" %in% names(stages)) for (age in setdiff(names(stages),"adult")) {
      estimates[[paste0("adult_minus_",age)]] <- compare_ages(estimates[[age]],estimates$adult)
    }
    dplyr::bind_rows(estimates,.id="age")
  }),.id="mark")
}
