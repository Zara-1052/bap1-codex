# From research/R in mariner_env   Rscript verification/rna/check_62f.R
source("verification/rna/mixture_tables.R")
source("62_mixture_critique/unknown_profiles.R")
# Check the closed form and 90,000 simulated pairs of feasible weights.
# Reuse the original generator and draw order, including its 5-class simplex.
test <- rbind(c(100,100),c(0,0))
for (R in c(1,1.5,2,4,9,25,100))
  stopifnot(abs(allowed_span(test,R)-200*(sqrt(R)-1)/(sqrt(R)+1))<1e-10)
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(47802L)
trials <- lapply(1:30,function(i) {
  m <- array_from_file(rng$uniform(0,100,size=reticulate::tuple(5L,2L)))
  bound <- reticulate::py_to_r(rng$uniform(1,8))
  b <- array_from_file(rng$dirichlet(array(rep(.6,5L)),3000L))
  factor <- array_from_file(rng$uniform(1,bound,size=reticulate::tuple(3000L,5L)))
  a <- b*factor
  a <- a/rowSums(a)
  observed <- max(a%*%m[,1]-b%*%m[,2])
  limit <- highest_difference(m,bound)[1]
  stopifnot(observed<=limit+1e-9)
  data.frame(trial=i,draws=nrow(a),bound=bound,largest=observed,limit=limit,row.names=NULL)
})
write.table(do.call(rbind,trials),"verification/rna/62f_odds.tsv",sep="\t",quote=FALSE,row.names=FALSE)
files <- c("missing_profiles.tsv.gz","recovery_ratios.tsv","measurement_sensitivity.tsv")
write_checks(do.call(rbind,lapply(files,check62,fitted=TRUE)),"verification/rna/62f.tsv")
