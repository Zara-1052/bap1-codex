# 65_gst_young/interaction_design.R
# Five collections each have their own baseline and mutant effect.
# A contrast is a named linear combination of those effects. A simple
# mean over runs gives an adult singleton the weight of a 5-v-5 run.
interaction_design <- function(sample_group,genotype,sample_id) {
  adult <- c("a250724","a250917","a260404")
  young <- c("P13","P12")
  g <- factor(sample_group,levels=c(adult,young))
  geno <- factor(genotype,levels=c("ctrl","mut"))
  stopifnot(!anyNA(g),!anyNA(geno),!anyDuplicated(sample_id))
  design <- model.matrix(~0+g+g:geno)
  rownames(design) <- sample_id
  colnames(design) <- make.names(colnames(design))
  stopifnot(qr(design)$rank==ncol(design))
  effect <- function(groups) {
    w <- setNames(numeric(ncol(design)),colnames(design))
    labels <- paste0("g",groups,".genomut")
    stopifnot(all(labels %in% names(w)))
    w[labels] <- 1/length(groups)
    w
  }
  tests <- list(young_mean=effect(young),adult_mean=effect(adult),
     adult_minus_young=effect(adult)-effect(young),
     a250917_minus_P13=effect("a250917")-effect("P13"),
     a260404_minus_P12=effect("a260404")-effect("P12"),
     P13=effect("P13"),P12=effect("P12"))
  list(design=design,tests=tests)
}
