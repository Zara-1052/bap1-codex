# 65_gst_runs/peak_correspondence.R
# Adult GST windows use 1-based closed endpoints. Store start0 and
# end explicitly so a coordinate sensitivity can be followed in 65gb03.
read_adult <- function(version) {
  fields <- c(key,"Conc","Conc_ctrl","Conc_mut","Fold","p.value","FDR")
  if (version=="feb") fields <- c(fields,"annotation")
  # Match the study's decimal parser before calculating any tied ranks.
  pd <- reticulate::import("pandas",convert=FALSE)
  d <- reticulate::py_to_r(pd$read_csv(table_file(version),sep="\t",usecols=fields,low_memory=FALSE))
  stopifnot(!anyDuplicated(d[key]),!anyNA(d[c("Fold","FDR")]))
  d$id <- seq_len(nrow(d))-1L
  d$start0 <- d$start-1L
  d$call <- ifelse(d$FDR<threshold,sign(d$Fold),0L)
  d$dconc <- d$Conc_mut-d$Conc_ctrl
  d
}
as_regions <- function(x) GRanges(x$seqnames,IRanges(x$start0+1L,x$end))
adult_pairs <- function(feb,aug) {
  hits <- findOverlaps(as_regions(feb),as_regions(aug))
  f <- queryHits(hits)
  a <- subjectHits(hits)
  bp <- pmin(feb$end[f],aug$end[a])-pmax(feb$start0[f],aug$start0[a])
  stopifnot(all(bp>0))
  data.frame(f,a,feb_id=feb$id[f],aug_id=aug$id[a],bp,
             feb_call=feb$call[f],aug_call=aug$call[a],feb_FDR=feb$FDR[f],
             feb_Fold=feb$Fold[f],feb_dconc=feb$dconc[f],
             feb_start=feb$start0[f],aug_start=aug$start0[a])
}

# One line per reference interval. Multiple overlapping calls can
# have both signs. Do not classify an absent test as a null result.
call_state <- function(reference,tested,up,down) {
  same <- (reference==1 & up>0) | (reference== -1 & down>0)
  opposite <- (reference==1 & down>0) | (reference== -1 & up>0)
  dplyr::case_when(!tested ~ "not_tested", up+down==0 ~ "tested_not_called",
    reference==0 ~ "called_(ref_not_called)",same & opposite ~ "called_mixed",
    same ~ "called_same",opposite ~ "called_opposite")
}
state_totals <- function(x,reference,label,direction) {
  from_feb <- direction=="Feb->Aug"
  prefixes <- if(from_feb) c("Feb up","Feb down","Feb all windows") else
                          c("Aug up","Aug down","Aug all regions")
  groups <- list(reference==1,reference== -1,rep(TRUE,length(x)))
  dplyr::bind_rows(lapply(1:3,function(i) {
    s <- x[groups[[i]]]
    data.frame(set=label,direction,group=prefixes[i],n=length(s),
      not_tested=sum(s=="not_tested"),tested_not_called=sum(s=="tested_not_called"),
      called_same=sum(s=="called_same"),called_opposite=sum(s=="called_opposite"),
      "called_(ref_not_called)"=sum(s=="called_(ref_not_called)"),
      called_mixed=if (from_feb) NA_integer_ else sum(s=="called_mixed"),check.names=FALSE)
  }))
}

# A region's minimum-q window and average change represent different
# questions. Fit the ordinary slope with an intercept in each subset.
compare_changes <- function(x,label) {
  both <- x[x$n_feb>0,]
  called_here <- both$aug_call!=0
  called_there <- both$feb_up+both$feb_down>0
  selections <- list("jointly tested"=rep(TRUE,nrow(both)),
    "called in either"=called_here | called_there,"called in both"=called_here & called_there,
    "called in both, Feb windows single-signed"=called_here & called_there & !both$feb_mixed_signs)
  stats <- c("feb_fold_minfdr","feb_fold_mean","feb_dconc_mean")
  results <- list()
  for (subset in names(selections)) for (field in stats) {
    d <- both[selections[[subset]],]
    change_feb <- d[[field]]
    change_aug <- if (field=="feb_dconc_mean") d$aug_dconc else d$aug_Fold
    results[[paste(subset,field)]] <- data.frame(set=label,group=subset,feb_statistic=field,
       n=nrow(d),sign_agree=mean(sign(change_feb)==sign(change_aug)),
       pearson=cor(change_feb,change_aug),spearman=cor(change_feb,change_aug,method="spearman"),
       slope_aug_on_feb=unname(coef(lm(change_aug~change_feb))[2]),
       median_aug=median(change_aug),median_feb=median(change_feb))
  }
  dplyr::bind_rows(results)
}
