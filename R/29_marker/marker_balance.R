# 29_marker/marker_balance.R
# Overlap weights for comparisons between disjoint response classes.
# Preserve the same high and low mass for every mark, library and bin.
source("29_polycomb/overlap_weights.R")
source("29_polycomb/chromosome_draws.R")
source("shared/precision.R")
response_pairs <- list(c("gain","other"),c("loss","other"),c("gain","loss"))
whole_keys <- c("first","other","population","method","n_first","n_other")
part_keys <- c("first","other","match","n_first","n_other")

# Match the mean and second moments separately, with chromosome
# intercepts in byte order. The first observed chromosome is the baseline.
context_design <- function(x,method,preliminary=FALSE,by_part=FALSE) {
  if (method=="raw") return(matrix(numeric(),nrow=nrow(x),ncol=0L))
  fields <- c("ln_bp","gc","cg","hidden",if (preliminary) "unresolved",
              "ln_transcripts","coding","two_strands","both_multi")
  squared <- c("ln_bp","gc","cg","hidden")
  if (method=="start") {
    fields <- c(fields,"Conc_ctrl")
    squared <- c(squared,"Conc_ctrl")
  }
  if (by_part) {
    x <- copy(x)
    x[,ln_promoter:=log(promoter_bp)]
    x[,ln_interior:=log(interior_bp)]
    fields <- c("ln_bp","hidden","gc","cg","ln_transcripts","two_strands","coding",
                "both_multi","ln_promoter","ln_interior")
    squared <- c("ln_bp","hidden","gc","cg","ln_promoter","ln_interior")
  }
  linear <- as.matrix(x[,..fields])
  storage.mode(linear) <- "double"
  second <- linear[,squared,drop=FALSE]^2
  colnames(second) <- paste0(squared,"_sq")
  all_chrom <- sort(unique(x$chrom),method="radix")
  chromosome <- 1*outer(x$chrom,all_chrom[-1L],"==")
  colnames(chromosome) <- all_chrom[-1L]
  cbind(linear,second,chromosome)
}

# Choose the two arms before looking at any readout. Equal weights
# retain all included regions. Adjusted primary fits exclude regions
# with unresolved sequence because none of the losses have such bases.
whole_selection <- function(d,arms,panel,method,preliminary=FALSE) {
  select <- d$class %in% arms
  if (panel=="unique_coding") select <- select & d$both_unique
  if (!preliminary && method!="raw") select <- select & d$unresolved==0
  x <- d[select]
  high <- x$class==arms[1L]
  stopifnot(min(sum(high),sum(!high))>100L)
  keys <- data.table(first=arms[1L],other=arms[2L],population=panel,method=method,
                     n_first=sum(high),n_other=sum(!high))
  list(keys=keys,rows=which(select),high=high,design=context_design(x,method,preliminary))
}
part_selection <- function(d,arms,rule) {
  select <- d$eligible & d$class %in% arms
  if (rule=="one_coding") select <- select & d$both_unique
  if (rule!="raw") select <- select & d$unresolved==0
  x <- d[select]
  high <- x$class==arms[1L]
  keys <- data.table(first=arms[1L],other=arms[2L],match=rule,n_first=sum(high),n_other=sum(!high))
  list(keys=keys,rows=which(select),high=high,design=context_design(x,rule,by_part=TRUE))
}

# Return arm membership, effective sizes, achieved balance and any
# failure. A failed comparison receives no replacement weights.
fit_regions <- function(d,choice,by_part=FALSE,fit_model=overlap_weights) {
  x <- d[choice$rows]
  keys <- choice$keys
  fit <- tryCatch({
    if (by_part && min(keys$n_first,keys$n_other)<50L)
      balance_failure("fewer than 50 regions in one group")
    value <- fit_model(choice$high,choice$design)
    if (min(1/sum(value$high^2),1/sum(value$low^2))<30)
      balance_failure(if (by_part) "effective size below 30" else "effective sample size below 30 in an arm")
    value
  },BalanceFailure=function(e)e)
  if (inherits(fit,"BalanceFailure")) return(list(unsupported=cbind(keys,error=conditionMessage(fit))))
  h <- fit$high
  l <- fit$low
  stopifnot(abs(sum(h)-1)<1e-10,abs(sum(l)-1)<1e-10,all(h*l==0),
            all(h[!choice$high]==0),all(l[choice$high]==0))
  summary <- cbind(keys,data.table(ess_first=1/sum(h^2),ess_other=1/sum(l^2),
                maximum=max(h,l),max_smd=max(c(0,abs(fit$balance$weighted_smd)))))
  if (by_part) {
    summary[,start_bp:=sum((h-l)*x$promoter_bp)]
    summary[,inside_bp:=sum((h-l)*x$interior_bp)]
    summary[,control_shift:=sum((h-l)*x$Conc_ctrl)]
    weights <- data.table(id=x$id,first_weight=h,other_weight=l)
  } else {
    summary[,weight_start:=sum((h-l)*x$Conc_ctrl)]
    summary[,weight_hidden:=sum((h-l)*x$hidden)]
    summary[,weight_length:=sum((h-l)*x$ln_bp)]
    weights <- data.table(id=x$id,case=h,control=l)
  }
  balance <- if (nrow(fit$balance)) cbind(keys,as.data.table(fit$balance)) else NULL
  list(support=summary,weights=cbind(weights,keys),balance=balance)
}

# Report each intended comparison, including a header-only failure
# table when all attempted fits have adequate support.
balance_tables <- function(fits) {
  collect <- function(field) rbindlist(lapply(fits,"[[",field))
  support <- collect("support")
  unsupported <- collect("unsupported")
  keys <- if ("match" %in% names(support)) part_keys else whole_keys
  if (!nrow(unsupported)) unsupported <- cbind(support[0L,..keys],error=character())
  stopifnot(nrow(support)+nrow(unsupported)==length(fits))
  list(support=support,unsupported=unsupported,weights=collect("weights"),balance=collect("balance"))
}

# One fixed comparison per table block, in the original response order.
# Splitting on counts avoids guessing arm membership from a fitted zero.
comparison_rows <- function(d,weights,info,by_part=FALSE) {
  keys <- if (by_part) part_keys else whole_keys
  cols <- if (by_part) c("first_weight","other_weight") else c("case","control")
  use <- weights[info,on=keys]
  ix <- match(use$id,d$id)
  stopifnot(!anyNA(ix),!anyDuplicated(ix),nrow(use)==info$n_first+info$n_other)
  group <- d$class[ix]==info$first
  stopifnot(sum(group)==info$n_first,all(d$class[ix][!group]==info$other))
  list(x=d[ix],index=ix,case=group,w=as.matrix(use[,..cols]))
}
