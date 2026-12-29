# Rscript verification/external/check_57x0607.R
source("57_alternatives/mixture_moments.R")
source("verification/external/em_review.R")
records <- readRDS(file.path(em_tables,"latent_sites.rds"))
id <- dplyr::bind_rows(lapply(names(records),function(id) {
  z <- records[[id]]
  data.frame(pair=assignments[id,"pair"],screen=assignments[id,"screen"],key=names(z))
}))
values <- do.call(c,unname(lapply(records,function(z) lapply(z,function(i) i-1L))))
checks <- list(review_members("latent",id,"key",values))
# In the fourth-power scale a difference of 1e-7 means 1e-15 in the
# underlying moment. Require exact signs and site identities.
checks <- c(checks,review_tests("latent","latent",c("group","minimum","method"),atol=1e-7),
       review_tests("latent","latent_strata",c("start","change"),atol=1e-7))
current <- read_tsv(file.path(em_tables,"mixture_examples.tsv"))
previous <- read_parquet(file.path(em_iterations,"latent/mixture_examples.parquet"))
checks$cases <- compare_tables(current,previous,"two-state examples",c("pair","screen"),
                             setdiff(names(current),c("pair","screen")),1e-10)

# Original algebra checks with the same PCG64 procedure. Vary the odds
# across 101 loci while holding them fixed across genotypes and states.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(12039L)
u <- array_from_file(rng$uniform(.01,.99,size=reticulate::tuple(101L,2L,10L)))
theta <- exp(array_from_file(rng$normal(size=101L)))
f <- theta*u/(1+(theta-1)*u)
avg <- function(x) apply(x,c(1,2),mean)
covariance <- avg(u*f)-avg(u)*avg(f)
gap <- avg(f)-avg(u)
control <- cbind(avg(f)[,1],avg(u)[,1])
mutant <- cbind(avg(f)[,2],avg(u)[,2])
k <- mixture_moments(control,mutant,control^2)[,"K"]
direct <- gap[,1]^2*covariance[,2]-gap[,1]*gap[,2]*covariance[,1]
stopifnot(max(abs(k-direct))<1e-14,min(gap[,1]^2*covariance[,2]-k)>= -1e-14)
prob <- array_from_file(rng$dirichlet(c(1,2,3),size=101L))
z <- control*prob[,1]+prob[,3]
m <- mixture_moments(control,z,control^2)
stopifnot(max(abs(m[,c("unchanged","unmodified","fully_modified")]-prob*gap[,1]^2))<1e-14)

# Integrate every count pair at depth two. These checks test the
# finite-count correction independently of the biological results.
expectation <- 0*m
for (i in 0:2) for (j in 0:2) {
  weight <- dbinom(i,2,control[,1])*dbinom(j,2,control[,2])
  count <- matrix(c(i,j),nrow=101L,ncol=2L,byrow=TRUE)
  expectation <- expectation+weight*mixture_moments(count/2,z,count*(count-1)/2)
}
stopifnot(max(abs(expectation-m))<1e-13)
cat("All 101 fixed-odds, three-state and exact finite-count identities passed\n")
save_comparison(do.call(rbind,checks),"verification/external/57x0607.tsv")
