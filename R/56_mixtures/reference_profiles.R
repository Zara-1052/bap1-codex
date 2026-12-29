# 56_mixtures/reference_profiles.R
# Estimate the range across measured class profiles on alternative
# position sets. The overlap rule identifies only a class difference.
source("56_mixtures/class_differences.R")
reference_methods <- c("local","cal7","cal79","overlap","all7")
reference_targets <- c("gain_A",paste0(shared_cases,"_T"))
bound_types <- list(strand="gain_A",strand_and_gain=c("gain_A","gain_T"),
      age_groups=c("gain_A","gain_T","loss_T"),levels=c("gain_T","loss_T"),
      all_levels=reference_targets[-1],all=reference_targets)
allowance <- list(points=c(0,0),relaxed=c(.5,1),very_relaxed=c(1,2))

# Require all four screens at every omission before taking the mean.
# Write the keys explicitly so calibrated values use the same support.
screen_averages <- function(d) {
  keys <- c(profile_keys,"outcome","omit")
  values <- d %>% group_by(across(all_of(keys))) %>%
     summarise(screens=n_distinct(split),total=mean(mean_T),slope=mean(A),.groups="drop") %>%
     filter(screens==4L)
  stopifnot(all(is.finite(values$total)),all(is.na(values$slope)==(values$outcome %in% adult_levels)))
  values
}
# Return one 20-value vector per class. For overlap the comparison
# with Granule is made on the two classes' common sites. Its zero
# reference is an algebraic origin, not a measurement of zero percent.
profile_matrix <- function(data,method,feature,classes) {
  group <- sub("_[AT]$","",feature)
  field <- if (endsWith(feature,"_A")) "slope" else "total"
  part <- data[data$group==group,]
  get <- function(rule,category,outcome) {
    z <- part[part$support==rule & part$category==category & part$outcome==outcome,]
    stopifnot(nrow(z)==20L,setequal(z$omit,0:19))
    z[[field]][order(z$omit)]
  }
  by_class <- function(name) {
    if (method=="all7") return(get("common","seven",name))
    if (method=="overlap") {
      if (name=="Granule") return(numeric(20))
      return(get("paired",name,name)-get("paired",name,"Granule"))
    }
    local <- get("per_class",name,name)
    if (method=="local") return(local)
    age <- sub("cal","age",method)
    local+get("external","all",age)-get("per_class",name,age)
  }
  y <- t(vapply(classes,by_class,numeric(20)))
  colnames(y) <- c("full",autosomes)
  stopifnot(all(is.finite(y)))
  y
}
# Only the total-modification targets come from lab dyad values.
# The slope targets will instead come from the pilot. For all7 the
# laboratory means must be restricted to the same seven-class support.
observed_targets <- function(data,method,features) {
  rule <- if (method=="all7") "common" else "external"
  part <- data[data$support==rule & data$omit==0L,]
  level_names <- setdiff(features,"gain_A")
  dplyr::bind_rows(lapply(level_names,function(feature) {
    d <- part[part$group==sub("_T$","",feature),]
    z <- setNames(d$total,d$outcome)
    sex <- z[c("mut_F","mut_M")]-z[c("ctrl_F","ctrl_M")]
    stopifnot(all(is.finite(sex)))
    data.frame(method,feature,all=mean(sex),female=sex[1],male=sex[2],row.names=NULL)
  }))
}
class_range <- function(q,method) {
  diff <- sweep(q,2,q["Granule",])
  intervals <- genomic_interval(t(diff))
  profiles <- data.frame(cell=rownames(q),level=if (method=="overlap") NA_real_ else q[,1],
      minus_granule=intervals$value,chr_low=intervals$lo,chr_high=intervals$hi,row.names=NULL)
  maximum <- apply(q,2,max)
  minimum <- apply(q,2,min)
  span <- maximum-minimum
  limits <- data.frame(min_class=rownames(q)[which.min(q[,1])],max_class=rownames(q)[which.max(q[,1])],
          high=maximum[1],low=minimum[1],span=span[1],min_omit_span=min(span[-1]),max_omit_span=max(span[-1]),
          max_granule_reduction=q["Granule",1]-minimum[1],row.names=NULL)
  list(profiles=profiles,limits=limits)
}
