# 53_sequence/within_window.R
# Fixed effects for genomic windows or for cells within a window.
# Each row of x is a CpG with nine predictors. Columns of y are assays
# in their recorded pool order. A cell ID can be a composite integer.
source("53_sequence/window_groups.R")
predictors <- c("A","B","TM","TH","E1","E2","D1","gc","extra_cg")
model_terms <- list(common=c("A","B","TM","D1","gc","extra_cg"),
          joint=c("A","B","TM","TH","D1","gc","extra_cg"),
          formation=c("A","B","E1","D1","gc","extra_cg"),
          titration=c("A","B","E1","E2","D1","gc","extra_cg"),
          substrates=c("A","B","TM","TH"))
# The last row contains the raw weighted sums for the level estimates.
# Centering only x is sufficient because its weighted deviations sum to
# zero within each stratum. Include a site-weighted sensitivity.
within_moments <- function(x,y,cell,equal=TRUE,weight=NULL) {
  stopifnot(ncol(x)==9,nrow(x)==nrow(y),length(cell)==nrow(y),!is.unsorted(cell))
  sizes <- rle(cell)$lengths
  id <- rep(seq_along(sizes),sizes)
  if (is.null(weight)) {
    center <- rowsum(x,id,reorder=FALSE)/sizes
    weight <- if (equal) 1/sizes[id] else rep(1,nrow(x))
  } else {
    stopifnot(length(weight)==nrow(x),min(weight)>0)
    mass <- as.vector(rowsum(weight,id,reorder=FALSE))
    center <- rowsum(x*weight,id,reorder=FALSE)/mass
  }
  z <- cbind((x-center[id, ,drop=FALSE])*weight,weight)
  m <- cbind(crossprod(z,x),weight=colSums(z),crossprod(z,y))
  rownames(m) <- c(predictors,"level")
  colnames(m)[1:10] <- c(predictors,"weight")
  stopifnot(all(is.finite(m)),max(abs(m[1:9,10]))<1e-6,max(abs(m[1:9,1:9]-t(m[1:9,1:9])))<1e-6)
  m
}
# Return every fitted slope and weighted response mean. Explicitly
# permit a constant extra-CG feature only for analyses excluding it.
fit_moments <- function(m,models=names(model_terms),drop=character()) {
  stopifnot(m[10,10]>0)
  xx <- m[1:9,1:9,drop=FALSE]
  xy <- m[1:9,-(1:10),drop=FALSE]
  output <- list("level mean"=m[10,-(1:10)]/m[10,10])
  for (k in predictors) {
    if (xx[k,k]<=1e-10) {
      if (!k %in% drop) stop("Constant predictor ",k)
    } else output[[paste("marginal",k)]] <- xy[k, ]/xx[k,k]
  }
  for (model in models) {
    variables <- setdiff(model_terms[[model]],drop)
    x <- xx[variables,variables,drop=FALSE]
    if (kappa(x,exact=TRUE)>=1e6) stop("Poorly conditioned model ",model)
    coef <- solve(x,xy[variables, ,drop=FALSE])
    for (k in variables) output[[paste(model,k)]] <- coef[k, ]
    if (model %in% c("joint","substrates","titration"))
      output[[paste(model,"both_TET")]] <- coef[3, ]+coef[4, ]
  }
  do.call(rbind,output)
}
# A small direct model with an intercept for each window verifies the
# transformation for multiple outcomes with either weighting scheme.
check_intercepts <- function(x,y,g) {
  id <- factor(g)
  fixed <- model.matrix(~0+id)
  n <- as.numeric(table(id))[id]
  differences <- list()
  for (equal in c(TRUE,FALSE)) {
    w <- if (equal) 1/n else rep(1,length(n))
    slope <- fit_moments(within_moments(x,y,g,equal))
    for (model in names(model_terms)) {
      terms <- model_terms[[model]]
      direct <- lm.wfit(cbind(x[,terms],fixed),y,w)$coefficients
      difference <- direct[terms, ,drop=FALSE]-slope[paste(model,terms), ,drop=FALSE]
      stopifnot(max(abs(difference))<1e-9,max(abs(colSums(y*w)/sum(w)-slope[1, ]))<1e-9)
      differences[[paste(model,equal)]] <- data.frame(model,equal_windows=equal,rows=nrow(y),
                     windows=nlevels(id),max_error=max(abs(difference)))
    }
  }
  dplyr::bind_rows(differences)
}
# Version-specific populations are part of the question. An unsupported
# combination is absent rather than a zero coefficient.
include_comparison <- function(group,version,mode) {
  if (mode=="standard") return(version=="primary")
  if (mode=="sparse") return(group %in% c("all","gain","loss","P20_low","P20_high","ub_gain","ring_gain"))
  if (version %in% c("depth5","shifted","site_weights"))
    return(group %in% c("all","gain","loss","ub_gain","ub_other","P20_high","P20_low",
       "gain_both","loss_ac_loss","gain_ac_loss","loss_both","stable","ring_gain"))
  group %in% c("all","gain","loss","gain_both","loss_ac_loss","P20_high","ub_gain")
}
# Map one assay panel onto its own support, then recompute counts where
# selection changes. A singleton cell is excluded even from the level.
word_groups <- function(location,y,scores,version,source,spec,available=NULL,mode="standard") {
  region <- location$region
  code <- location$code
  method <- if (version %in% scores$styles) version else "primary"
  index <- if (version=="shifted") location$shift else code
  x <- scores$profiles[method,index+1L, ]
  stopifnot(nrow(x)==nrow(y),nrow(y)==length(region))
  ok <- if (is.null(available)) rep(TRUE,length(region)) else available
  if (version=="lim_free") ok <- ok & !scores$risk[code+1L]
  if (version=="no_extra") ok <- ok & x[,"extra_cg"]<0
  if (version=="depth5") ok <- ok & rowSums(y[,seq(5,ncol(y),5),drop=FALSE]<5)==0
  if (version=="palindrome") ok <- ok & code==scores$complement[code+1L]
  if (!is.null(available) || !all(ok)) {
    sizes <- tabulate(region[ok],nrow(location$windows))
    ok <- ok & sizes[region]>=2
  }
  groups <- group_table(location$masks)
  rows <- matrices <- list()
  for (i in seq_len(nrow(groups))) {
    group <- groups$group[i]
    split <- groups$split[i]
    if (!include_comparison(sub("_restored$","",group),version,mode)) next
    keep <- which(ok & location$masks[[i]][region])
    if (length(keep)<2L) next
    id <- region[keep]
    tiles <- 1L+sum(diff(id)>0)
    moment <- within_moments(x[keep, ,drop=FALSE],y[keep, ,drop=FALSE],id,equal=version!="site_weights")
    stopifnot(length(keep)>=2L*tiles)
    if (version!="site_weights") stopifnot(abs(moment[10,10]-tiles)<1e-5)
    key <- names(location$masks)[i]
    rows[[key]] <- data.frame(source,version,spec,group,split,tiles,dyads=length(keep),cells=tiles)
    matrices[[key]] <- moment
  }
  list(meta=dplyr::bind_rows(rows),matrices=unname(matrices))
}
# Bind sets of sufficient statistics in calculation order. The original
# stored matrix identifiers count from zero separately in each assay.
save_moments <- function(parts,chr,root) {
  meta <- dplyr::bind_rows(lapply(parts,"[[","meta"))
  matrices <- unlist(lapply(parts,"[[","matrices"),recursive=FALSE,use.names=FALSE)
  keys <- c("source","version","spec","group","split")
  stopifnot(nrow(meta)>0,!anyDuplicated(meta[keys]),nrow(meta)==length(matrices))
  index <- ave(seq_len(nrow(meta)),meta$source,FUN=seq_along)-1L
  meta <- data.frame(chrom=chr,index,meta)
  path <- file.path(root,paste0(chr,".rds"))
  saveRDS(list(meta=meta,matrices=matrices),path)
  cat(chr,root,nrow(meta),"sets of weighted cross-products\n")
  data.frame(chrom=chr,n=nrow(meta),bytes=file.size(path),sha256=digest::digest(file=path,algo="sha256"))
}
