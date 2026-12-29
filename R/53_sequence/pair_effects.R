# 53_sequence/pair_effects.R
# Inputs are sums over eligible windows. Calculate each ratio anew
# after a chromosome deletion. No pseudocount enters an odds ratio.
source("45_acquisition/genomic_intervals.R")
pair_key <- c("population","method","feature","contrast","group","design")
support_key <- c("windows","high","low","pairs","available")
pair_quantities <- function(sums) {
  n <- sums[,"windows"]
  result <- list()
  for (form in forms) {
    if (!paste0(form,"_h0") %in% colnames(sums)) next
    high0 <- 100*sums[,paste0(form,"_h0")]/n
    low0 <- 100*sums[,paste0(form,"_l0")]/n
    high1 <- 100*sums[,paste0(form,"_h1")]/n
    low1 <- 100*sums[,paste0(form,"_l1")]/n
    values <- list(h0=high0,l0=low0,h1=high1,l1=low1,start=high0-low0,end=high1-low1,
        high=high1-high0,low=low1-low0,difference=(high1-high0)-(low1-low0))
    result[paste(form,names(values),sep="_")] <- values
  }
  for (key in sub("_p$","",grep("_p$",colnames(sums),value=TRUE))) {
    p <- sums[,paste0(key,"_p")]
    q <- sums[,paste0(key,"_q")]
    ok <- p>0 & q>0
    value <- rep(NA_real_,length(p))
    value[ok] <- log2(p[ok]/q[ok])
    result[[key]] <- value
    result[[paste0(key,"_mass")]] <- (p+q)/n
  }
  # Share of measured H among typed modification is a ratio of means.
  # The HM terms above instead compare same-window cross-products.
  if ("H_start" %in% names(result)) {
    percent <- function(key) {
      h <- result[[paste0("H_",key)]]
      m <- result[[paste0("M_",key)]]
      100*h/(h+m)
    }
    result$share_start <- percent("h0")-percent("l0")
    result$share_end <- percent("h1")-percent("l1")
    result$share_difference <- result$share_end-result$share_start
  }
  do.call(cbind,result)
}
# Complete a split-by-chromosome grid before calculating statistics.
# A missing chromosome is a zero contribution. An absent screen is a
# distinct failure, even if its remaining screens have broad coverage.
paired_intervals <- function(rows) {
  stopifnot(!anyDuplicated(rows[c(pair_key,"split","chrom")]))
  header <- rows[1,pair_key,drop=FALSE]
  keys <- sort(unique(rows$split))
  ordered <- identical(keys,"00") || identical(keys,"batch") || identical(keys,age_screens)
  if (!ordered) return(list(unsupported=data.frame(header,reason="incomplete assignments")))
  fields <- setdiff(names(rows),c(pair_key,"split","chrom"))
  summaries <- lapply(keys,function(k) {
    selected <- rows[rows$split==k, ]
    sums <- fill_autosomes(selected,fields)
    jack_totals(sums)
  })
  complete <- do.call(rbind,lapply(summaries,function(x) x[1,support_key]))
  bounds <- list()
  for (key in support_key) {
    bounds[[paste0(key,"_min")]] <- min(complete[,key])
    bounds[[paste0(key,"_max")]] <- max(complete[,key])
  }
  ids <- data.frame(header,bounds,row.names=NULL)
  if (bounds$windows_min<100 || min(vapply(summaries,function(x) min(x[,"windows"]),0))<40)
      return(list(unsupported=data.frame(ids,measure=NA_character_,
                          reason="fewer than 100 windows, or fewer than 40 on omission")))
  measurements <- lapply(summaries,pair_quantities)
  average <- Reduce("+",measurements)/length(keys)
  valid <- colSums(!is.finite(average))==0
  issue <- if (any(!valid)) data.frame(ids,measure=colnames(average)[!valid],reason="zero product")
  full <- do.call(rbind,lapply(measurements,function(m) m[1, ,drop=FALSE]))
  values <- genomic_interval(average[,valid,drop=FALSE])
  values$split_low <- apply(full[,valid,drop=FALSE],2,min)
  values$split_high <- apply(full[,valid,drop=FALSE],2,max)
  list(result=data.frame(ids,values,row.names=NULL),
       detail=data.frame(header,split=keys,complete,full,row.names=NULL),unsupported=issue)
}
summarize_pairs <- function(data) {
  data$design <- ifelse(data$split=="batch","other_halves","main")
  groups <- split(seq_len(nrow(data)),do.call(paste,data[pair_key]))
  pieces <- lapply(groups,function(i) paired_intervals(data[i, ]))
  get_rows <- function(name) dplyr::bind_rows(lapply(pieces,"[[",name))
  results <- get_rows("result")
  omissions <- get_rows("unsupported")
  if (!nrow(omissions)) {
    fields <- c(pair_key,as.vector(outer(support_key,c("_min","_max"),paste0)),"measure")
    omissions <- data.frame(results[0,fields],reason=character())
  }
  list(estimates=results,assignments=get_rows("detail"),unsupported=omissions)
}
