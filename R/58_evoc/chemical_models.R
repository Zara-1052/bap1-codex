# 58_evoc/chemical_models.R
# Compare the same six enzyme and shifted-control predictors in EM and
# evoC. The response in evoC separates two known modifications and an
# untyped remainder. The unclassified fraction has its own denominator.
source("58_evoc/strand_values.R")
source("57_em/strand_model.R")
evoc_groups <- c("gain","stable","loss","gain_KR","gain_Aclow","gain_neither_noac","background")
evoc_rules <- c("each1","all1","all3","within1","within3","each3")
chemical_terms <- c(evoc_forms,"M_minus_halfT","M_minus_H","depth","uncalled_fraction")
development_terms <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut","P12","adult","normal","mut_age","interaction")
chemical_assignments <- function(pools=evoc_pools()) {
  jobs <- list()
  for (i in seq_len(nrow(age_folds))) {
    e <- age_folds$early[i]
    a <- age_folds$late[i]
    plan <- age_roles(e,a,pools)
    for (sex in c("F","M")) {
      ids <- plan$test[,match(sex,c("F","M"))]
      samples <- pools[ids, ]
      stopifnot(!length(intersect(plan$screen,ids)),
        all(samples$batch==c(3,3,3-a,3-a)),
        all(endsWith(samples$sample_id[1:2],paste0(sex,"-",3-e))),
        all(toupper(substr(samples$sex,1,1))==sex))
      jobs[[paste0(e,a,sex)]] <- list(early=e,adult=a,screen=paste0(e,a),sex=sex,
              selected=plan$screen,test=ids)
    }
  }
  jobs
}
# Return the eligible row numbers for the given sample. "within"
# requires both strands in the four pools in this test, "all" all 16.
eligible_strands <- function(sites,rule,sample,each,held,all_pools) {
  minimum <- if (startsWith(rule,"each")) each[,sample] else
               if (startsWith(rule,"within")) held else all_pools
  cutoff <- if (endsWith(rule,"1")) 1L else 3L
  which(sites & minimum>=cutoff)
}
strand_chemistry <- function(x,i,j) {
  delta <- vapply(x$percent,function(y) y[i,1,j]-y[i,2,j],numeric(length(i)))
  depth <- x$depth[i, ,j]
  uncalled <- 100*(1-depth/x$total[i, ,j])
  z <- cbind(delta,M_minus_halfT=delta[,"M"]-.5*delta[,"T"],M_minus_H=delta[,"M"]-delta[,"H"],
             depth=log2(depth[,1]/depth[,2]),uncalled_fraction=uncalled[,1]-uncalled[,2])
  stopifnot(identical(colnames(z),chemical_terms),min(depth)>0,all(is.finite(z)),
            max(abs(z[,1]-rowSums(z[,2:4])))<1e-8)
  z
}
# Use the same contrasts for every DNA quantity. The earliest four
# rows show the fitted values before any subtraction.
age_contrasts <- function(models) {
  early <- models[[2]]-models[[1]]
  late <- models[[4]]-models[[3]]
  all <- c(models,list(early,late,models[[3]]-models[[1]],models[[4]]-models[[2]],late-early))
  result <- array(NA_real_,c(length(all),dim(early)),dimnames=c(list(development_terms),dimnames(early)))
  for (j in seq_along(all)) result[j, , , ] <- all[[j]]
  result
}
