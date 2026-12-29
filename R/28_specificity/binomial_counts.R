# 28_specificity/binomial_counts.R
# Given the total number of observed fragments per interval and date,
# sample the mutant count at the zero-excess fraction. Independent
# callers use a separate seed for the DiffBind-sized tails.
binomial_peaks <- function(table,dates,reference,first_seed,draws=5L) {
  offset <- offset_matrix(table,dates,reference)
  counts <- date_matrices(table,dates)
  n <- counts$mut+counts$ctrl
  stopifnot(all(n>=0L),all(n==round(n)))
  storage.mode(n) <- "integer"
  odds <- sweep(power_two(offset),2L,dates$N_mut,"*")
  probability <- odds/sweep(odds,2L,dates$N_ctrl,"+")
  ok <- rowSums(!is.finite(probability))==0L
  if (!any(ok)) stop("No supported peak for ",reference)
  selected <- which(ok)
  basis <- table[selected,.(peak=selected-1L,chrom,start,end,cre,T,readable_bp)]
  fields <- paste0("off_",reference,"_",dates$date)
  basis[,(fields):=data.table::as.data.table(offset[ok,,drop=FALSE])]
  probs <- probability[ok,,drop=FALSE]
  total <- n[ok,,drop=FALSE]
  pieces <- vector("list",draws)
  for (j in seq_len(draws)) {
    seed <- as.integer(first_seed+j-1L)
    rng <- np$random$default_rng(seed)
    m <- reticulate::py_to_r(rng$binomial(np$array(total,dtype="int64"),np$array(probs,dtype="float64")))
    stopifnot(all(m>=0L),all(m<=total))
    c <- total-m
    part <- data.table::copy(basis)
    part[,(paste0("m_",dates$date)):=data.table::as.data.table(m)]
    part[,(paste0("c_",dates$date)):=data.table::as.data.table(c)]
    part[,draw:=j-1L]
    pieces[[j]] <- part
  }
  data.table::rbindlist(pieces)
}
