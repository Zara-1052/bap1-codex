# 62_mixture_critique/developmental_profiles.R
# Recover each selected tile by full coordinate. R indices are one-based.
ranked_members <- function(windows,ranks) {
  key <- function(x) paste(x$chrom,x$start,sep="/")
  reference <- key(windows)
  stopifnot(!anyDuplicated(reference))
  choices <- list()
  for (code in screens) for (arm in c("A","B")) {
    d <- ranks[ranks$screen==code & ranks$arm==arm,]
    i <- match(key(d),reference)
    stopifnot(!anyNA(i),!anyDuplicated(i),all(windows[[paste0("gain",code)]][i]),
              all(windows$arm[i]==arm),all(d$rank==seq_len(nrow(d))))
    choices[[paste(code,arm)]] <- i
  }
  choices
}

# The age columns interleave total modified and other labels. Collapse
# two normal He animals per age, then keep exact matches with >=3 calls
# for both animals at both ages. In nanopore combine recordings within
# each animal and strand before calculating four equally weighted rates.
alternate_references <- function(z) {
  raw <- z$he[,c(1,3,5,7)]
  he <- cbind(he7=rowMeans(raw[,1:2]),he79=rowMeans(raw[,3:4]))
  missing <- rowSums(z$depth[,c(1,3,5,7)]<3L)>0 | !z$exact
  he[missing,] <- NA_real_
  rates <- list()
  for (mouse in 1:2) for (strand in 1:2) {
    first <- (mouse-1L)*2L+1L
    count <- z$nano[,first,strand,1:3]+z$nano[,first+1L,strand,1:3]
    depth <- rowSums(count)
    stopifnot(min(depth[z$nano_main])>=10L)
    rates[[length(rates)+1L]] <- measured_percent(count[,1]+count[,2],depth)
  }
  nano <- rowMeans(do.call(cbind,rates))
  nano[!z$nano_main] <- NA_real_
  cbind(he,nanopore=nano)
}

# Contrast, arm levels and alternate reference sets from the same
# chromosome weights. Unknown classes may have separate weights by
# assignment or by panel in the last two, more permissive calculations.
developmental_limits <- function(pairs,metadata,sizes) {
  average <- function(arm) Reduce("+",lapply(pairs,"[[",arm))/length(pairs)
  a <- average("A")
  b <- average("B")
  difference <- a-b
  change_a <- a[,"mut"]-a[,"ctrl"]
  change_b <- b[,"mut"]-b[,"ctrl"]
  target <- change_b-change_a
  tests <- list(delta_A=change_a,delta_B=change_b,contrast=target)
  levels <- list(A=a,B=b,D=difference)
  for (field in colnames(a)) for (key in names(levels)) tests[[paste0(field,"_",key)]] <- levels[[key]][,field]
  contrasts <- list(c("P7","P21"),c("P7","Granule"),c("P21","Granule"),c("P12","Granule"),
                    c("P12","ctrl"),c("P7","ctrl"),c("P21","ctrl"))
  for (pair in contrasts) {
    if (!all(pair %in% colnames(a))) next
    for (key in names(levels)) {
      name <- paste0(pair[1],"_minus_",pair[2],"_",key)
      tests[[name]] <- levels[[key]][,pair[1]]-levels[[key]][,pair[2]]
    }
  }
  refs <- colnames(a)[-(1:4)]
  mature <- intersect(refs,twelve)
  groups <- list(stages=c("P7","P21","P12","ctrl"))
  if (length(mature)) {
    groups$mature <- mature
    groups$with_stages <- c(mature,"P7","P21")
    groups$all_known <- c(refs,"P12")
  }
  records <- list()
  tag <- data.frame(metadata,n_A=min(sizes$A),n_B=min(sizes$B))
  for (group in names(groups)) {
    columns <- groups[[group]]
    z <- difference[,columns]
    span <- row_span(z)
    separate <- lapply(pairs,function(p) row_span((p$A-p$B)[,columns]))
    tests[[paste0(group,"_range")]] <- span
    tests[[paste0(group,"_gap")]] <- target-span
    tests[[paste0(group,"_gap_free_split")]] <- target-Reduce("+",separate)/length(pairs)
    tests[[paste0(group,"_gap_free_panel")]] <- target-row_span(a[,columns])-row_span(b[,columns])
    odds <- if (group=="all_known") required_odds(cbind(a[1,columns],b[1,columns]),target[1]) else NA_real_
    records[[group]] <- data.frame(tag,term=paste0(group,"_range_extrema"),value=span[1],
      hi_type=columns[which.max(z[1,])],lo_type=columns[which.min(z[1,])],odds_for_target=odds,
      low=NA_real_,high=NA_real_,row.names=NULL)
  }
  ci <- t(vapply(tests,interval,numeric(2)))
  measures <- data.frame(tag,term=names(tests),value=vapply(tests,"[",0,1L),hi_type=NA_character_,
     lo_type=NA_character_,odds_for_target=NA_real_,low=ci[,1],high=ci[,2],row.names=NULL)
  rbind(do.call(rbind,records),measures)
}
