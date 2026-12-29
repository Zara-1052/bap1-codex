# 58_evoc/section_58k_product_checks.R
# Can read reuse or a change in the total fraction alone generate the share effect?
# Unit: an enumerated multinomial count pattern or a simulated dyad, with no biological inference.
# Inputs: 58i–j product formulas and original synthetic distributions and seeds.
# Outputs: tables/share_identity.tsv, factorial_identity.tsv and product_identity.tsv.
# Working directory: research/R
# Rscript 58_evoc/section_58k_product_checks.R

source("58_evoc/chemical_products.R")
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(196351L)
n <- 19000L
chrom <- rep(1:19,each=n/19L)

# 1. Fix the conditional H share across genotypes but permit it
# to vary by dyad, age and strand. Shrink toward either boundary
# with the same multiplier on the two strands.
total <- array_from_file(rng$uniform(.07,.96,reticulate::tuple(n,4L,2L)))
p <- array_from_file(rng$uniform(.1,.8,reticulate::tuple(n,2L,2L)))[,c(1,1,2,2),]
results <- list()
for (boundary in 0:1) {
  scale <- array_from_file(rng$uniform(.4,.97,reticulate::tuple(n,2L,1L)))[,,1]
  for (side in 1:2) total[,c(2,4),side] <- boundary+(total[,c(1,3),side]-boundary)*scale
  y <- array(c(total,total*(1-p),total*p,total*0),c(n,4,2,4),dimnames=list(NULL,NULL,NULL,evoc_forms))
  diagnostic <- share_residuals(chrom,y)
  term <- c("proportional_T","proportional_unmodified")[boundary+1]
  selected <- startsWith(diagnostic$tags$endpoint,"conditional_H") | diagnostic$tags$endpoint==term
  check <- max(abs(diagnostic$values[,selected]))
  for (name in share_types) for (both in c(TRUE,FALSE)) {
    fit <- share_changes(chrom,y,name,both)
    effect <- fit$tags$effect %in% c("P12","adult")
    results[[length(results)+1L]] <- data.frame(boundary,chemical=name,both,
           max_genotype=max(abs(fit$values[,effect])),max_residual=check)
  }
}
test <- do.call(rbind,results)
print(test)
stopifnot(max(test$max_genotype)<1e-8,max(test$max_residual)<1e-9)
write_precise(test,file.path(evoc_tables,"share_identity.tsv"))

# 2. Enumerate every allocation to M, H, untyped and C. For each
# depth, compare the expected factorial estimator with the known
# product. A zero modified count contributes a zero numerator.
rng <- np$random$default_rng(233415L)
factorial <- do.call(rbind,lapply(c(2,3,8),function(n) {
  probabilities <- array_from_file(rng$dirichlet(rep(1,4)))
  patterns <- as.matrix(expand.grid(M=0:n,H=0:n,untyped=0:n))
  patterns <- patterns[rowSums(patterns)<=n,,drop=FALSE]
  patterns <- cbind(patterns,C=n-rowSums(patterns))
  mass <- apply(patterns,1,dmultinom,prob=probabilities)
  total <- rowSums(patterns[,1:3])
  values <- cbind(patterns[,1:3],T=total)
  expectation <- colSums(values*(total-1)*mass/(n*(n-1)))
  pr <- c(probabilities[1:3],sum(probabilities[1:3]))
  stopifnot(abs(sum(mass)-1)<1e-12)
  data.frame(depth=n,patterns=nrow(patterns),form=colnames(values),
        truth=pr*pr[4],expectation,raw=colSums(values*total*mass/n^2),row.names=NULL)
}))
print(factorial)
stopifnot(max(abs(factorial$expectation-factorial$truth))<1e-12)
write_precise(factorial,file.path(evoc_tables,"factorial_identity.tsv"))

# 3. In noiseless profiles the symmetric split equals the change
# in T times the mean share plus the change in share times mean T.
cells <- array_from_file(rng$dirichlet(rep(1,4),size=reticulate::tuple(300L,2L,2L)))[,,,1:3]
t <- cells[,,,1]+cells[,,,2]+cells[,,,3]
z <- array(c(t,cells),c(300,2,2,4),dimnames=list(NULL,NULL,NULL,evoc_forms))
raw <- chemical_products(z,array(2,dim(t)),"raw")
error <- do.call(rbind,lapply(evoc_forms[-1],function(form) {
  r <- z[,,,form]/t
  amount <- (t[,2,]-t[,1,])*(r[,2,]+r[,1,])/2*raw$weight
  composition <- (r[,2,]-r[,1,])*(t[,2,]+t[,1,])/2*raw$weight
  data.frame(form,amount=max(abs(amount-raw$terms[[paste0(form,"_from_T")]])),
                 composition=max(abs(composition-raw$terms[[paste0(form,"_from_share")]])))
}))
print(error)
stopifnot(max(as.matrix(error[,-1]))<1e-11)
write_precise(error,file.path(evoc_tables,"product_identity.tsv"))
cat("Identity checks only. Saved in",evoc_tables,"\n")
