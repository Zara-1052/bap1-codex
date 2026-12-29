# verification/rna/check_97r01_02.R
# Rscript verification/rna/check_97r01_02.R from research/R in mariner_env
# Keys, eligibility and sample sizes must be exact. The original exported
# 10-digit estimates, 12-digit weights and unrounded means are distinct.
source("shared/precision.R")
out <- "97_rna_discussion/tables"
old <- "../investigations/long_genes/results"
panels <- "../investigations/perturbation_rna/results"
input <- "19_long_genes/tables"
read <- function(name) read.delim(file.path(out,paste0(name,".tsv")))
original <- function(name) read.delim(file.path(old,paste0("lab100_",name,".tsv.gz")),quote="")
check_values <- function(a,b,keys,fields,name,absolute=1e-9,relative=1e-9) {
  id <- function(x) do.call(paste,c(x[keys],sep=" "))
  stopifnot(!anyDuplicated(id(a)),!anyDuplicated(id(b)),setequal(id(a),id(b)))
  b <- b[match(id(a),id(b)),]
  x <- as.matrix(a[fields])
  y <- as.matrix(b[fields])
  stopifnot(all(is.finite(x)),all(is.finite(y)))
  d <- abs(x-y)
  bad <- which(d>absolute+relative*abs(y),arr.ind=TRUE)
  if (nrow(bad)) {
    print(rbind(a[bad[1,1],c(keys,fields)],b[bad[1,1],c(keys,fields)]))
    stop(name)
  }
  worst <- which(d==max(d),arr.ind=TRUE)[1,]
  data.frame(name,rows=nrow(a),fields=length(fields),differing=sum(d!=0),maximum=max(d),
             worst=id(a)[worst[1]],field=fields[worst[2]],absolute,relative)
}
weights <- read("long_genes")
ref <- original("weights")
ref$weight <- ref$external
stopifnot(identical(weights$gid,ref$gid),identical(weights$panel,ref$panel),
          all(weights$main==as.logical(ref$main)),all(sign(weights$weight)==sign(ref$weight)))
checks <- list()
checks$weights <- check_values(weights,ref,"gid","weight","gene weights",1e-12,5.01e-12)
balance <- read("long_balance")
prior <- subset(original("balance"),design=="external" & covariate %in% balance$covariate)
prior$Brd4 <- prior$mean1
prior$Etv1 <- prior$mean0
checks$balance <- check_values(balance,prior,"covariate",c("Brd4","Etv1","std_difference"),"weighted means")
results <- read("long_contrasts")
measurements <- read("long_libraries")
old_fit <- subset(original("contrasts"),design=="external" & age=="adult" & metric %in% results$metric)
old_libraries <- subset(original("libraries"),design=="external" & age=="adult" & metric %in% results$metric)
identity <- c("metric","units","n_ctrl","n_mut","n1","n0")
columns <- c("estimate","se","df","lo","hi","ctrl","mut","ess1","ess0")
checks$contrasts <- check_values(results,old_fit,identity,columns,"published 10-digit intervals",1e-9,1e-9)
stopifnot(all(results$n_features==14L),all(results$n1==65L),all(results$n0==33L))
checks$signals <- check_values(measurements,old_libraries,c("metric","sample","genotype"),
                              c("group1","group0","contrast"),"published 10-digit library scores",1e-9,1e-9)

# Independently refit each library contrast by R's Welch test or QR.
profiles <- readRDS(file.path(input,"lab100_profiles.rds"))
direct <- lapply(results$metric,function(metric) {
  a <- profiles[[paste0("adult_",metric)]]
  y <- measurements[measurements$metric==metric,]
  score <- y$contrast[match(a$labels,y$sample)]
  stopifnot(!anyNA(score))
  if (ncol(a$design)==2L) {
    t <- t.test(score[a$mutant],score[!a$mutant])
    value <- unname(t$estimate[1]-t$estimate[2])
    interval <- t$conf.int
  } else {
    model <- lm(score~0+a$design)
    value <- unname(coef(model)[1])
    interval <- confint(model,1)
  }
  data.frame(metric,estimate=value,lo=interval[1],hi=interval[2])
})
checks$direct <- check_values(results,do.call(rbind,direct),"metric",c("estimate","lo","hi"),
                               "Welch or QR intervals",1e-9,0)
raw <- subset(read.delim(file.path(panels,"signature_library_models_verified.tsv")),
              stage=="adult" & panel %in% c("brd4","etv1") & direction=="gain_minus_loss" &
              measure=="matched_background")
raw$matching <- "background"
joint <- subset(read.delim(file.path(panels,"specificity_adjusted_library_models_verified.tsv")),
              stage %in% c("adult","adult_salmon") & contrast %in% c("brd4_gain_minus_loss","etv1_gain_minus_loss"))
joint$panel <- sub("_gain_minus_loss$","",joint$contrast)
new <- read("signature_models")
fields <- c("mut_minus_ctrl","ci_low","ci_high","pvalue","control_mean","mutant_mean")
keys <- c("stage","panel","matching","residual_df")
checks$raw <- check_values(subset(new,matching=="background"),raw,keys,fields,"broader signatures")
checks$joint <- check_values(subset(new,matching!="background"),joint,
    c(keys,"initial_a","initial_b","used_a","used_b"),fields,"state and support")
proof <- do.call(rbind,checks)
print(proof)
write_precise(proof,"verification/rna/97r01_02.tsv")
