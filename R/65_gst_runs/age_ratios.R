# 65_gst_runs/age_ratios.R
# One genotype at a time. Join the normalized export back to the
# independently established sample and region keys before grouping.
age_counts <- function(g) {
  version <- paste0("age",g)
  samples <- read_gst("age_samples.tsv")
  samples <- samples[samples$genotype==g,]
  regions <- read_gst("regions.rds",file.path(run_tables,"age_models",g))
  pd <- reticulate::import("pandas",convert=FALSE)
  data <- reticulate::py_to_r(pd$read_csv(table_file(version,TRUE),index_col=0L))
  stopifnot(identical(peak_key(data),peak_key(regions)),identical(names(data)[-(1:5)],samples$column))
  x <- as.matrix(data[samples$column])
  groups <- with(samples,list(p90=column[run==250724],sep=column[run==250917],apr=column[run==260404 & age=="adult"],
                    p13=column[run==260226],p12=column[run==260404 & age=="young"]))
  stopifnot(identical(unname(lengths(groups)),c(2L,5L,1L,5L,2L)),setequal(unlist(groups),colnames(x)))
  list(x=x,samples=samples,regions=regions,groups=groups)
}
log_ratio <- function(x,a,b,pseudo=1) {
  stopifnot(!length(intersect(a,b)),length(a)>0,length(b)>0)
  log2(rowMeans(x[,a,drop=FALSE])+pseudo)-log2(rowMeans(x[,b,drop=FALSE])+pseudo)
}
slope <- function(x,y) cov(x,y)/var(x)

# Within a single run of five libraries there are 5 choices for
# the numerator and choose(4,2) pairs of remaining replicates.
# Recompute the comparison between dates without any of those three.
peer_tests <- function(x,groups) {
  rows <- d <- w <- list()
  for (run in c("250917","260226")) {
    lib <- if (run=="250917") groups$sep else groups$p13
    for (one in lib) {
      pairs <- combn(setdiff(lib,one),2,simplify=FALSE)
      for (pair in pairs) {
        omit <- c(one,pair)
        adult <- setdiff(groups$sep,omit)
        young <- setdiff(groups$p13,omit)
        label <- paste0("null ",run,": ",one," vs ",paste(pair,collapse="+"))
        rows[[label]] <- data.frame(run,one,pair=paste(pair,collapse="+"),ratio=label,
                          adult=paste(adult,collapse="+"),young=paste(young,collapse="+"))
        w[[label]] <- log_ratio(x,one,pair)
        d[[label]] <- log_ratio(x,adult,young)
      }
    }
  }
  list(key=do.call(rbind,rows),d=do.call(cbind,d),w=do.call(cbind,w))
}

# Identical strengths stay together. The first interval is closed
# on both ends and each following interval is closed on its right.
strength_deciles <- function(strength) {
  limits <- unique(quantile(strength,seq(0,1,.1),type=7,names=FALSE))
  cut(strength,breaks=limits,include.lowest=TRUE,labels=FALSE)
}
# Remove each strength stratum mean before fitting with an intercept.
# The matched baseline weighs each stratum by the number of selected
# regions, leaving strata with no selections at zero weight.
within_strength <- function(d,w,strata) {
  x <- d-ave(d,strata,FUN=mean)
  y <- w-ave(w,strata,FUN=mean)
  c(slope=slope(x,y),r=cor(x,y))
}
matched_rate <- function(selection,outcome,strata) {
  rates <- tapply(outcome,strata,mean)
  mean(rates[as.character(strata[selection])])
}
