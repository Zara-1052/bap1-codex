# 87_activity_limits/section_87u02_one_control.R
# Can any flattening of one control library explain an adult mutant ratio?
# Unit: a distinct measured H3K27ac count among weighted atlas sites, within one library.
# Inputs: 87t02 core counts and 87t06 two-column external weights.
# Outputs: tables/control_curve.tsv and bound_examples.rds.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u02_one_control.R

source("87_activity_limits/profile_data.R")
source("87_activity_limits/curve_limits.R")
data <- read_profiles()
groups <- history_pair(data$groups,"Zhao")
library_name <- "H3K27acLateCtrl1"
signal <- data$sites[[library_name]]

# 1. At each observed count add up the high and low weights. A curve
# can keep a stronger site level with a weak site, or let it retain
# the original fold difference. It may also take any step in between.
s <- support(signal,groups)
example <- extremes(s,show_curve=TRUE)
print(head(example$curve))
print(example$observed)
print(example$bounds)
lp <- linear_bounds(s)
print(lp)
stopifnot(max(abs(lp-example$bounds))<2e-6)
write_precise(example$curve,file.path(limit_tables,"control_curve.tsv"))

# 2. To check the recursion, try both allowed extremes of each
# adjacent step. A zero bin may map to either zero or the lowest
# positive fitted value. Exhaustive search is feasible for 8 cells.
enumerate <- function(x,a,b) {
  choices <- as.matrix(expand.grid(rep(list(0:1),length(x)-1L)))
  y <- matrix(1,nrow(choices),length(x))
  first <- if (x[1]==0) 2L else 1L
  if (first==2L) y[,1] <- choices[,1]
  for (j in (first+1L):length(x))
    y[,j] <- y[,j-1]*(x[j]/x[j-1])^choices[,j-1L]
  range(log2((y%*%a)/(y%*%b)))
}
# 3. These are solver tests only. The independent PCG64 streams
# choose continuous counts, masses and occasional disjoint support.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(584734L)
examples <- lapply(0:159,function(i) {
  x <- sort(array_from_file(rng$uniform(.01,25.0,8L)))
  if (i%%2==1) x[1] <- 0
  a <- array_from_file(rng$dirichlet(rep(1,8)))
  b <- array_from_file(rng$dirichlet(rep(1,8)))
  if (i%%3!=0) {
    a[5:8] <- b[1:4] <- 0
    a <- scale_group(a[array_from_file(rng$permutation(8L))+1L])
    b <- scale_group(b[array_from_file(rng$permutation(8L))+1L])
  }
  support_points <- support(x,cbind(a,b))
  result <- extremes(support_points)
  exhaustive <- enumerate(x,a,b)
  independent <- linear_bounds(support_points)
  admissible <- cbind(x,sqrt(x),rep(2,8),pmin(x,4),(3+x)^.65)
  ratios <- log2(as.vector(a%*%admissible)/as.vector(b%*%admissible))
  stopifnot(min(ratios)>=result[1]-1e-9,max(ratios)<=result[2]+1e-9)
  c(x,a,b,result,max(abs(result-exhaustive)),max(abs(result-independent)))
})
test <- do.call(rbind,examples)
colnames(test) <- c(paste0("x",1:8),paste0("a",1:8),paste0("b",1:8),"low","high","exhaustive_error","lp_error")
print(apply(test[,27:28],2,max))
a <- c(0,0,1)
b <- c(1,0,0)
stopifnot(max(test[,27:28])<1e-7,all(limits(c(1,2,4),cbind(a,b))==c(0,2)),
       all(limits(c(1,2,4),cbind(b,a))==c(-2,0)),all(limits(rep(1,3),cbind(a,b))==0))
saveRDS(test,file.path(limit_tables,"bound_examples.rds"))
cat(nrow(test),"small checks and one real control in",limit_tables,"\n")
