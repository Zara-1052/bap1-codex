# 47_progression/section_47f_disjoint_controls.R
# How much of the adult response follows the control age trajectory
# when different pools measure the two contrasts?
# Unit: one region for the fit, one chromosome per omission.
# Inputs: 47d matched DNA panels and 16 pool labels.
# Outputs: 47_progression/tables/{projection,omissions,pooled_scores}.tsv.gz
# and assignments.tsv. Working directory: research/R
# Rscript 47_progression/section_47f_disjoint_controls.R

suppressPackageStartupMessages(library(dplyr))
source("47_progression/measurements.R")
source("shared/precision.R")
folder <- "47_progression/measurements"
tables <- "47_progression/tables"
pools <- read.delim(file.path(tables,"pools.tsv"))
sources <- read.delim(file.path(tables,"populations.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
autosomes <- paste0("chr",1:19)

# 1. In the first split of the 25 kb grid, subtract the early controls
# from the adult controls in one half. In the other half subtract
# adult control from mutant. Reverse their roles, then average.
halves <- age_halves()
first <- halves[[1]][[1]]
second <- halves[[1]][[2]]
grid <- readRDS(file.path(folder,"grid.rds"))
share <- get_dna(grid,"grid","share")
v <- share$value
D1 <- drop(v %*% (first["ac",]-first["yc",]))
D2 <- drop(v %*% (second["ac",]-second["yc",]))
a1 <- drop(v %*% (first["am",]-first["ac",]))
a2 <- drop(v %*% (second["am",]-second["ac",]))
center <- function(x) x-mean(x)
age_response <- mean((center(D1)*center(a2)+center(D2)*center(a1))/2)
age_power <- mean(center(D1)*center(D2))
adult_power <- mean(center(a1)*center(a2))
print(head(data.frame(share$regions[c("id","ncg")],D1,D2,a1,a2)))
cat("First centered slope",age_response/age_power,
    "aligned fraction",age_response^2/(age_power*adult_power),"\n")

# 2. Use the same weights for four more comparisons. D and U are
# age changes in controls and mutants. The interaction is both a-y
# and U-D. Each column of the weights represents an observed pool.
basis <- rbind(D=c(-1,0,1,0),U=c(0,-1,0,1),y=c(-1,1,0,0),
               a=c(0,0,-1,1),interaction=c(1,-1,-1,1))
both <- basis[,rep(1:4,each=4)]/4
split_weights <- lapply(halves,function(split) {
  w1 <- basis %*% split[[1]]
  w2 <- basis %*% split[[2]]
  stopifnot(all(w1*w2==0),all((w1+w2)/2==both))
  list(w1,w2)
})
assignments <- bind_rows(lapply(seq_along(halves),function(i)
  data.frame(split=i-1L,pools,half=ifelse(colSums(halves[[i]][[1]])>0,1L,2L))))
write_precise(assignments,file.path(tables,"assignments.tsv"))
pairs <- data.frame(predictor=c("D","D","D","D","y"),response=c("a","y","interaction","U","a"))

# 3. A 16 by 16 matrix holds the mean product of each pair of
# libraries. Subtract a chromosome's sums and counts before centering.
# This refits each projection on the actual remaining observations.
library_moments <- function(v,chrom) {
  row_ids <- split(seq_len(nrow(v)),factor(chrom,levels=autosomes))
  n <- lengths(row_ids)
  sums <- vapply(row_ids,function(i) colSums(v[i,,drop=FALSE]),numeric(16))
  products <- lapply(row_ids,function(i) crossprod(v[i,,drop=FALSE]))
  total <- Reduce("+",products)
  stopifnot(all(sum(n)-n>1),isTRUE(all.equal(total/nrow(v),crossprod(v)/nrow(v),tolerance=1e-10)))
  m <- sapply(0:19,function(k) {
    if (k==0) return(rowSums(sums)/sum(n))
    (rowSums(sums)-sums[,k])/(sum(n)-n[k])
  })
  raw <- c(list(total/sum(n)),lapply(1:19,function(k) (total-products[[k]])/(sum(n)-n[k])))
  list(means=m,raw=raw)
}
project <- function(H) {
  products <- lapply(split_weights,function(w) w[[1]] %*% H %*% t(w[[2]]))
  g <- Reduce("+",products)/length(products)
  list(disjoint=(g+t(g))/2,shared=both %*% H %*% t(both))
}

# 4. Report both through-zero and centered fits. A negative estimated
# cross-power can occur if two halves disagree. Retain the estimate and
# leave undefined ratios missing, without truncating other ratios to one.
positive_ratio <- function(a,b) ifelse(b>0,a/b,NA_real_)
interval <- function(x) {
  omitted <- x[-1]
  half <- qt(.975,18)*sqrt(18/19*sum((omitted-mean(omitted))^2))
  c(estimate=x[1],lo=x[1]-half,hi=x[1]+half,min_drop=min(omitted),max_drop=max(omitted))
}
fit_projection <- function(panel,metric,v,chrom,centered,moments) {
  means <- both %*% moments$means
  fits <- lapply(seq_along(moments$raw),function(k) {
    H <- moments$raw[[k]]
    if (centered) H <- H-tcrossprod(moments$means[,k])
    project(H)
  })
  if (panel %in% c("long","genes")) {
    # Direct contrast-by-contrast check on individual regions.
    z <- if (centered) sweep(v,2,colMeans(v)) else v
    direct <- lapply(split_weights,function(w) crossprod(tcrossprod(z,w[[1]]),tcrossprod(z,w[[2]]))/nrow(z))
    cross <- Reduce("+",direct)/length(direct)
    stopifnot(max(abs(fits[[1]]$disjoint-(cross+t(cross))/2))<1e-8,
              max(abs(fits[[1]]$shared-crossprod(tcrossprod(z,both))/nrow(z)))<1e-8)
  }
  result <- drops <- list()
  power <- function(method,i,j) vapply(fits,function(f) f[[method]][i,j],0)
  for (k in seq_len(nrow(pairs))) for (method in c("disjoint","shared")) {
    i <- pairs$predictor[k]
    j <- pairs$response[k]
    x <- power(method,i,i)
    y <- power(method,j,j)
    xy <- power(method,i,j)
    slope <- positive_ratio(xy,x)
    fraction <- ifelse(x>0 & y>0,xy^2/(x*y),NA_real_)
    offset <- if (centered) means[j,]-slope*means[i,] else rep(0,20)
    residual <- y-2*slope*xy+slope^2*x
    key <- data.frame(panel,metric,centered,method,predictor=i,response=j,n=nrow(v))
    terms <- list(slope=slope,offset=offset,fraction=fraction)
    uncertainty <- unlist(lapply(terms,interval))
    names(uncertainty) <- sub("_estimate$","",chartr(".","_",names(uncertainty)))
    result[[paste(i,j,method)]] <- data.frame(key,x_mean=means[i,1],y_mean=means[j,1],
      x_power=x[1],y_power=y[1],product=xy[1],projected_power=fraction[1],residual_power=residual[1],
      x_repeatability=positive_ratio(x[1],power("shared",i,i)[1]),
      y_repeatability=positive_ratio(y[1],power("shared",j,j)[1]),as.list(uncertainty))
    if (i=="D" && j=="a" && method=="disjoint")
      drops <- data.frame(key,drop=c("all",autosomes),slope,offset,fraction,x_power=x,y_power=y,xy)
  }
  list(projection=bind_rows(result),omissions=drops)
}

# 5. Score one library using the opposite half's control age vector.
# The training P12 centroid is zero. One unit equals the training
# difference from that centroid to the adult control centroid.
library_scores <- function(H,panel,metric,centered) {
  out <- list()
  for (i in seq_along(halves)) for (batch in 1:2) {
    train <- halves[[i]][[3-batch]]
    test <- halves[[i]][[batch]]
    selected <- which(colSums(test)>0)
    d <- train["ac",]-train["yc",]
    stopifnot(all(train[,selected]==0))
    product <- drop(d %*% H)
    value <- (product[selected]-sum(product*train["yc",]))/sum(product*d)
    key <- pools[selected,]
    out[[paste(i,batch)]] <- data.frame(split=i-1L,adult_batch=batch,centered,
      library=key$sample_id,stage=key$stage,condition=key$condition,score=value,panel,metric)
  }
  bind_rows(out)
}

# 6. Cross the four measures with the same region sets as in 47e.
# The library scores have a smaller, prespecified set of panels.
score_sets <- c("grid","genes","genes_single","long","atac_loss","atac_gain","ub_gain","ring_gain")
by_source <- function(origin) {
  data <- readRDS(file.path(folder,paste0(origin,".rds")))
  out <- list()
  for (panel in names(data$populations)) for (metric in c("mc","hmc","total","share")) {
    x <- get_dna(data,panel,metric)
    m <- library_moments(x$value,x$regions$chrom)
    for (adjust in c(FALSE,TRUE)) {
      fit <- fit_projection(panel,metric,x$value,x$regions$chrom,adjust,m)
      if (panel %in% score_sets) {
        H <- m$raw[[1]]
        if (adjust) H <- H-tcrossprod(m$means[,1])
        fit$pooled_scores <- library_scores(H,panel,metric,adjust)
      }
      out[[paste(panel,metric,adjust)]] <- fit
    }
  }
  cat(origin,length(out),"populations, measures and centering choices\n")
  out
}
results <- parallel::mclapply(unique(sources$source),by_source,mc.cores=workers)
stopifnot(all(vapply(results,is.list,TRUE)))
pieces <- do.call(c,results)
projection <- bind_rows(lapply(pieces,"[[","projection"))
omissions <- bind_rows(lapply(pieces,"[[","omissions"))
scores <- bind_rows(lapply(pieces,"[[","pooled_scores"))
print(projection %>% filter(centered,method=="disjoint",predictor=="D",response=="a",
        panel %in% c("grid","genes","long")) %>%
        dplyr::select(panel,metric,n,slope,slope_lo,slope_hi,offset,fraction))
write_precise(projection,file.path(tables,"projection.tsv.gz"),10)
write_precise(omissions,file.path(tables,"omissions.tsv.gz"),10)
write_precise(scores,file.path(tables,"pooled_scores.tsv.gz"),10)
saveRDS(list(projection=projection,omissions=omissions,scores=scores),file.path(tables,"projection.rds"))
cat("Projection and omission estimates in",tables,"\n")
