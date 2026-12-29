# Rscript verification/external/check_57x10.R
source("57_alternatives/sparse_change.R")
source("verification/external/em_review.R")
records <- readRDS(file.path(em_tables,"sparse_sites.rds"))
id <- dplyr::bind_rows(lapply(records,"[[","meta"))
values <- lapply(records,function(z) cbind(z$rows-1L,z$reverse))
key <- c("minimum","selection","comparison","endpoint")
# The largest fixed multiplier on a second moment is 30². Allow
# 1e-10 for its summation and all subsequent interval calculations.
checks <- c(list(review_members("sparse",id,key[1:2],values)),
      review_tests("sparse","sparse",key,atol=1e-10))
failed <- read_tsv("57_alternatives/historical/failed_ratio.tsv")
stopifnot(all(failed$screen==22),all(failed$pair=="M1"),all(failed$minimum==5),
          all(failed$comparison=="pair"),all(failed$endpoint=="odds"),identical(failed$omit[!failed$allowed],17L))
previous <- read_tsv(file.path(em_iterations,"sparse_initial/stopped.tsv"))
names(previous)[3] <- "raw_second"
checks$failure <- compare_tables(failed[names(previous)],previous,"failed odds series",
     numeric_fields=names(previous),atol=1e-13)
old <- readLines("../reviews/em_alternatives/logs/sparse.log")
stopifnot(any(grepl("exit 1",old)),any(grepl("u>mu**2",old,fixed=TRUE)))
# Integrate over every four-way outcome at depth three. This checks
# the factorial estimator including the odds numerator and shifted gap.
y <- as.matrix(expand.grid(rep(list(0:3),4L)))
moments <- change_moments(y/3,y*(y-1)/6)
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(351L)
curves <- array_from_file(rng$random(reticulate::tuple(20L,4L)))
for (j in 1:20) {
  p <- curves[j,,drop=FALSE]
  probability <- Reduce("*",lapply(1:4,function(i) dbinom(y[,i],3,p[i])))
  target <- change_moments(p,p^2)
  for (term in names(moments)) {
    integrated <- as.vector(crossprod(probability,moments[[term]]))
    stopifnot(abs(target[[term]][2]-target[[term]][1]^2)<1e-13,
              max(abs(integrated-target[[term]]))<1e-13)
  }
}
cat("Integrated 20 parameter sets over 256 outcomes for all three endpoints\n")
save_comparison(do.call(rbind,checks),"verification/external/57x10.tsv")
