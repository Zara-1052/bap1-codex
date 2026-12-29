# Rscript verification/external/check_82c.R
# Repeat the exact PCG64 input and primal numerical validation from
# weight.py. The source maximum allowed primal vs dual gap is 3e-6.
# Then compare actual first-split weights to full binary precision.
source("82_spatial_matches/entropy_balance.R")
source("verification/core/compare.R")
source("shared/precision.R")
np <- reticulate::import("numpy",convert=FALSE)
solver <- reticulate::import("scipy.optimize",convert=FALSE)
rng <- np$random$default_rng(31821L)
ridge <- .003
tech <- list()
log <- readLines("../investigations/discordance/logs/weights_test.log")
for (k in 2:4) {
  n <- 15L*k
  x <- array_from_file(rng$normal(size=reticulate::tuple(n,4L)))
  group <- rep(seq_len(k),each=15L)
  x[,2] <- x[,2]+(group-1L)*.4
  data <- np$ascontiguousarray(x)
  center <- array_from_file(np$mean(data,axis=0L))
  spread <- array_from_file(np$std(data,axis=0L))
  x <- sweep(sweep(x,2L,center),2L,spread,"/")
  fit <- balance_arms(x,group,ridge,column_major=FALSE)
  # Minimize entropy of the mass itself, with positivity bounds
  # and k separate equality constraints, one per response group.
  group_rows <- np$ascontiguousarray(outer(1:k,group,"==")*1.0)
  objective <- function(w) {
    z <- array_from_file(w)
    means <- rowsum(x*z,group)
    d <- sweep(means,2L,colMeans(means))
    loss <- sum(z*log(z))+.5*sum(d^2)/ridge
    gradient <- log(z)+1+rowSums(x*d[group, ])/ridge
    reticulate::tuple(loss,np$array(gradient))
  }
  equality <- reticulate::dict(type="eq",fun=function(w) np$subtract(np$matmul(group_rows,w),1),
                                  jac=function(w) group_rows)
  ans <- solver$minimize(objective,np$array(rep(k/n,n)),jac=TRUE,method="SLSQP",
          constraints=equality,bounds=rep(list(reticulate::tuple(1e-12,1)),n),
          options=reticulate::dict(ftol=1e-12,maxiter=1000L))
  stopifnot(isTRUE(reticulate::py_to_r(ans$success)))
  direct <- array_from_file(ans$x)
  # Reproduce the order of the source's matrix sums as a second
  # implementation of the same primal objective. The first fit
  # above uses native R arithmetic.
  matrix <- np$ascontiguousarray(x)
  column <- function(y) np$expand_dims(y,1L)
  primitive <- function(w) {
    terms <- np$multiply(column(w),matrix)
    means <- np$sum(np$reshape(terms,reticulate::tuple(k,15L,4L)),axis=1L)
    d <- np$subtract(means,np$mean(means,axis=0L))
    entropy <- np$sum(np$multiply(w,np$log(w)))
    penalty <- np$divide(np$multiply(.5,np$sum(np$multiply(d,d))),ridge)
    z <- np$sum(np$multiply(matrix,np[["repeat"]](d,15L,axis=0L)),axis=1L)
    gradient <- np$add(np$add(np$log(w),1),np$divide(z,ridge))
    reticulate::tuple(np$add(entropy,penalty),gradient)
  }
  reference <- solver$minimize(primitive,np$array(rep(k/n,n)),jac=TRUE,method="SLSQP",
          constraints=equality,bounds=rep(list(reticulate::tuple(1e-12,1)),n),
          options=reticulate::dict(ftol=1e-12,maxiter=1000L))
  stopifnot(isTRUE(reticulate::py_to_r(reference$success)))
  ordered <- array_from_file(reference$x)
  original_gap <- max(abs(ordered-fit$weight))
  row <- strsplit(grep(paste("weight gap",k),log,value=TRUE)," ")[[1]]
  stopifnot(original_gap<3e-6,abs(original_gap-as.numeric(row[8]))<1e-13)
  gap <- max(abs(direct-fit$weight))
  cat(k,"groups, maximum primal-dual gap",gap,"source",row[8],"\n")
  stopifnot(gap<3e-6,abs(max(fit$gap)-as.numeric(tail(row,1)))<1e-11)
  tech[[k]] <- data.frame(groups=k,primal=direct,dual=fit$weight,difference=direct-fit$weight,
               ordered=ordered,ordered_gap=original_gap,recorded_gap=as.numeric(row[8]),actual_gap=gap,sd_gap=max(fit$gap))
}
write_precise(do.call(rbind,tech),"verification/external/82c_primal_rebuilt.tsv")
old <- "../investigations/discordance/results"
ref <- read_parquet(file.path(old,"balance_w.parquet"))
x <- ref[ref$mask=="main" & ref$spec=="group" & ref$rot==0 & ref$fold==0 & ref$model=="control",
         c("group","row","w")]
names(x)[3] <- "weight"
a <- read.delim("82_spatial_matches/tables/first_weights.tsv")
save_comparison(compare_tables(a,x,"first fitted weights",c("group","row")),"verification/external/82c_rebuilt.tsv")
