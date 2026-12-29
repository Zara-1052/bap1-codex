# Rscript verification/external/check_57x09.R
source("57_alternatives/recovery_products.R")
source("verification/external/em_review.R")
key <- c("orientation","affected","sample","support")
detail <- read_tsv(file.path(em_tables,"recovery_screens.tsv.gz"))
members <- readRDS(file.path(em_tables,"recovery_sites.rds"))
stopifnot(all(vapply(members,function(z) length(z$missing),0L)==detail$eligible-detail$observed))
ids <- lapply(members,function(z) cbind(z$i-1L,z$side))
# 1e-9 points for sums of weighted products, with 1e-11 relative for
# depth weights and effective sizes. Require signs and coverage exactly.
checks <- c(list(review_members("recovery",detail,key,ids)),
           review_tests("recovery","recovery",key,c("eligible","observed","windows")))
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(43812L)
uniform <- function(a,b,size) array_from_file(rng$uniform(a,b,size=size))
p <- uniform(.05,.95,reticulate::tuple(500L,2L))
z <- (p/(1-p))*uniform(.25,2,500L)
truth <- z/(1+z)
b <- uniform(.3,3,500L)
for (condition in c("modified","unmodified")) {
  rate <- uniform(.4,1.6,500L)
  m <- if (condition=="modified") rate else 1
  u <- if (condition=="unmodified") rate else 1
  factor <- truth[,1]*m+(1-truth[,1])*u
  measured <- cbind(p,truth[,1]*m/factor,truth[,2])
  result <- recovery_terms(measured,factor*b,b)
  stopifnot(max(abs(result[,"obs"]-result[,paste0("pred_altered_",condition)]))<1e-12,
     max(abs(result[,"mod_num"]-m*result[,"mod_den"]))<1e-12,
     max(abs(result[,"unmod_num"]-u*result[,"unmod_den"]))<1e-12)
}
cat("Verified prediction and rate identities for two channels on 500 sites\n")
save_comparison(do.call(rbind,checks),"verification/external/57x09.tsv")
