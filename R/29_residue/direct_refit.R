# 29_residue/direct_refit.R
# Verify repeated assignments from direct source measurements and
# refit each comparison with an independent logistic model.
source("29_residue/independent_models.R")
source("shared/measurements.R")
decode_ids <- function(value) as.integer(strsplit(value,",",fixed=TRUE)[[1L]])
paired_change <- function(d,mark,n) {
  values <- function(group) as.matrix(d[,paste(mark,group,seq_len(n),sep="_"),with=FALSE])
  values("mut")-values("ctrl")
}
# The two ages use separate residual variances. Only RNA controls
# 1, 2 and 4 supplied the earlier control expression covariate.
direct_age <- function(w,counts,meta) {
  y <- as.vector(crossprod(w[,1L]-w[,2L],counts))
  separate <- lapply(c("p12","adult"),function(age) {
    use <- which(rna_reserved(meta) & meta$stage==age)
    d <- copy(meta[use])
    d[,mutant:=as.integer(condition=="mut")]
    d[,collection:=interaction(sex,age_days,collection_date,birth_date,drop=TRUE)]
    d[,score:=y[use]]
    fit <- lm(score~collection+mutant,d)
    data.table(estimate=unname(coef(fit)["mutant"]),variance=vcov(fit)["mutant","mutant"],
               df=as.numeric(df.residual(fit)))
  })
  interaction <- age_increment(separate[[1L]],separate[[2L]])
  result <- rbind(separate[[1L]],separate[[2L]],interaction[,.(estimate,variance,df)])
  result[,half:=qt(.975,df)*sqrt(variance)]
  result[,.(age=gene_ages,estimate,low=estimate-half,high=estimate+half,df)]
}
# Reconstruct each cutoff from four logged measurements. For
# a decline the larger of the two estimates must be below the
# threshold. For the rise the smaller must be above it.
direct_profile <- function(di,tri,me1,plan) {
  k <- decode_ids(plan$di)
  t <- decode_ids(plan$tri)
  v <- decode_ids(plan$check)
  a <- decode_ids(plan$me1)
  b <- decode_ids(plan$me1_hold)
  stopifnot(identical(sort(c(k,t,v)),1:6),identical(sort(c(a,b)),1:4),
            all(c(k[1],t[1],v[1])<=3L),all(c(k[2],t[2],v[2])>3L))
  lower <- pmax(rowMeans(me1[,a]),rowMeans(me1[,b])) < -.25
  trimethyl <- pmax(rowMeans(tri[,t]),rowMeans(tri[,v])) < -.1
  higher <- pmin(rowMeans(di[,k]),rowMeans(di[,v])) > .1
  list(enrolled=lower & trimethyl,high=higher,code=4L*lower+2L*trimethyl+higher,
       uses4=4L %in% c(k,v))
}
direct_weights <- function(d,group) {
  fields <- c(basic_gene,history_marks,"all_me1","all_tri")
  design <- as.data.frame(scale(as.matrix(d[group$enrolled,..fields])))
  selected <- group$high[group$enrolled]
  model <- glm(selected~.,data=design,family=binomial(),control=glm.control(epsilon=1e-12,maxit=120))
  stopifnot(model$converged)
  p <- fitted(model)
  w <- cbind(selected*(1-p),(!selected)*p)
  full <- matrix(0,nrow(d),2L)
  full[group$enrolled,] <- sweep(w,2L,colSums(w),"/")
  full
}
# Hold the location and marker definitions fixed while changing
# the eligibility of replicate 4 or the width of a GC covariate.
summarize_refit <- function(weights,partitions,d,counts,meta,loss) {
  panels <- list(all=rep(TRUE,nrow(partitions)),omit_S8=!partitions$uses_H3K36me2_index4)
  results <- sites <- list()
  for (group in names(panels)) {
    use <- panels[[group]]
    mass <- apply(weights[,,use,drop=FALSE],1:2,mean)
    stopifnot(max(abs(colSums(mass)-1))<2e-6)
    fits <- direct_age(mass,counts,meta)
    rate <- as.vector(crossprod(mass,loss))
    results[[group]] <- cbind(group=group,assignments=sum(use),fits,min_adult=min(partitions$adult[use]),
       max_adult=max(partitions$adult[use]),min_age=min(partitions$age[use]),max_age=max(partitions$age[use]),
       n_high=sum(mass[,1L]>0),down_high=sum(loss & mass[,1L]>0),n_other=sum(mass[,2L]>0),
       down_other=sum(loss & mass[,2L]>0),rate_high=rate[1L],rate_other=rate[2L])
    sites[[group]] <- cbind(group=group,d[,.(landmark,id10)],high=mass[,1L],other=mass[,2L],RNA_down=loss)
  }
  list(effects=rbindlist(results),weights=rbindlist(sites))
}
