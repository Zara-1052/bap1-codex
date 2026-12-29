# 59_cerebellar_dnmt/sparse_coefficients.R
# Convert the chromosome contributions to rates and fitted effects.
# Use a single population per estimate across the 19 deletions. A
# removed chromosome can leave too few observations for a regression.
source("59_cerebellar_dnmt/chromosome_totals.R")
dnmt_keys <- c("mode","group","sample","metric")
dnmt_summary <- function(values) {
  # Rows are the full genome and omissions, columns the four screens.
  stopifnot(identical(dim(values),c(20L,4L)),all(is.finite(values)))
  mean <- rowMeans(values)
  deleted <- mean[-1]
  se <- sqrt(18/19*sum((deleted-base::mean(deleted))^2))
  half <- qt(.975,18)*se
  data.frame(value=mean[1],lo=mean[1]-half,hi=mean[1]+half,se,
             screen_min=min(values[1,]),screen_max=max(values[1,]),row.names=NULL)
}
# Sum each signed class separately. Matrix rows remain the seven
# predictors and the first seven columns of each matrix remain X'X.
combine_dnmt <- function(pieces) {
  combine <- function(field) jack_totals(do.call(rbind,lapply(pieces,"[[",field)))
  frames <- lapply(pieces,"[[","gram")
  all <- Reduce("+",frames)
  signed <- setNames(lapply(dnmt_classes,function(name) {
    jack_totals(do.call(rbind,lapply(pieces,function(piece) piece$signed[name,])))
  }),dnmt_classes)
  list(counts=combine("counts"),sums=combine("sums"),
           gram=c(list(all),lapply(frames,function(x) all-x)),signed=signed)
}
sparse_fit <- function(gram) {
  xx <- gram[,dnmt_terms]
  xy <- gram[,dnmt_responses]
  if (kappa(xx,exact=TRUE)>=1e4) {
    print(xx)
    stop("Weak score design")
  }
  beta <- solve(xx,xy)
  stopifnot(max(abs(xx%*%beta-xy))<1e-6)
  beta
}
# If mean modification differs but the gap stays fixed, a plus-only
# observation transmits twice the shift with positive sign and a minus
# observation twice the shift with negative sign. Estimate this part for
# both the exact score and the displaced score, tracking each version.
sparse_coefficients <- function(data,mode,adjust_displaced=TRUE) {
  support <- as.list(data$counts[1,])
  value <- list()
  windows <- data$counts[,"windows"]
  if (min(windows)>=30) value$window_T <- data$sums[,"by_window"]/windows
  if (mode=="same_window") return(list(values=value,support=support["windows"]))
  if (mode=="same_strand") support <- support[c("dyads","windows","plus","minus","both")]
  n <- data$counts[,"dyads"]
  reference <- mode %in% adjusted_rules
  additional <- reference || mode=="same_strand"
  if (min(n)>=30) {
    value$T <- data$sums[,"T"]/n
    if (reference) {
      value$placed_T <- data$sums[,"placed_T"]/n
      value$T_minus_reference <- value$T-value$placed_T
    }
  }
  if (mode=="observed") return(list(values=value,support=support))
  change <- if (reference) value$T_minus_reference else value$T
  if (min(n)>=100L) {
    beta <- vapply(data$gram,sparse_fit,matrix(0,7,6))
    dimnames(beta) <- list(dnmt_terms,dnmt_responses,c("full",autosomes))
    for (term in dnmt_terms) value[[term]] <- beta[term,"gap",]
    if (additional) for (term in if (adjust_displaced) c("A","A21") else "A") {
      slope <- beta[term,"imbalance",]
      sampling <- 2*change*slope
      centered <- value[[term]]-sampling
      value[[paste0(term,"_sampling")]] <- sampling
      value[[paste0(term,"_centered")]] <- centered
      value[[paste0(term,"_imbalance")]] <- 100*slope
      if (reference) {
        value[[paste0(term,"_reference")]] <- beta[term,"reference_gap",]
        value[[paste0(term,"_net")]] <- centered-beta[term,"reference_gap",]
      }
    }
  }
  for (name in dnmt_classes) {
    z <- data$signed[[name]]
    count <- z[,"count"]
    paired <- mode %in% paired_rules
    fields <- if (paired) oriented_fields[1:8] else oriented_fields[1:3]
    for (field in fields) support[[paste(name,field,sep="_")]] <- z[1,field]
    if (paired && count[1]>0) support[[paste0(name,"_raw_gap")]] <- z[1,"gap_sum"]/count[1]
    if (min(count)<30L || min(n)<30L) next
    value[[name]] <- z[,"gap_sum"]/count
    if (paired) {
      value[[paste0(name,"_high")]] <- z[,"high_rate_sum"]/count
      value[[paste0(name,"_low")]] <- z[,"low_rate_sum"]/count
    }
    if (additional)
      value[[paste0(name,"_centered")]] <- value[[name]]-2*change*z[,"imbalance_sum"]/count
    if (reference) value[[paste0(name,"_reference")]] <- z[,"reference_gap_sum"]/count
  }
  list(values=value,support=support)
}
