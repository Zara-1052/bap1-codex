# 69_granule_dna/lambda_summary.R
# Check a systematic sample from each mate directly on the unconverted
# phage and raw FASTQ. pos0 is the physical base on the forward genome.
check_lambda_calls <- function(x,reads,reference,run) {
  checked <- list()
  for (mate in 1:2) {
    sub <- x[x$mate==mate,]
    rows <- seq.int(1L,nrow(sub),by=max(1L,nrow(sub)%/%1000L))
    test <- sub[rows,]
    at <- test$pos0+1L
    base <- substring(reference,at,at)
    shift <- ifelse(test$reverse==1L,-1L,1L)
    neighbor <- substring(reference,at+shift,at+shift)
    cg <- neighbor==ifelse(test$reverse==1L,"C","G")
    index <- match(test$spot,reads$spot)
    raw <- if (mate==1L) reads$a[index] else reads$b[index]
    quality <- if (mate==1L) reads$qa[index] else reads$qb[index]
    cycle <- test$cycle+1L
    expected <- (if (mate==1L) c("T","C") else c("A","G"))[test$retained+1L]
    q <- utf8ToInt(paste0(substring(quality,cycle,cycle),collapse=""))-33L
    ok <- base==ifelse(test$reverse==1L,"G","C") & cg==test$cg &
          substring(raw,cycle,cycle)==expected & q==test$phred
    if (!all(ok)) {
      print(test[which(!ok)[1],])
      stop("Failed lambda base check at ",run)
    }
    checked[[mate]] <- data.frame(run,mate,source_index=test$source_index)
  }
  do.call(rbind,checked)
}

# A stricter endpoint check keeps the first start/length/strand/position
# in this lane. All policies subsequently retain one call per spot and
# physical cytosine. The independent-mate tests filter before deduplication.
lambda_support <- function(x,lane,fragments) {
  masks <- list(both=rep(TRUE,nrow(x)),Q30=x$phred>=30L,R1=x$mate==1L,R2=x$mate==2L,
                endpoints=!duplicated(x[c("start","length","reverse","pos0")]))
  rows <- list()
  for (rule in names(masks)) {
    candidates <- x[masks[[rule]],]
    distinct <- candidates[!duplicated(candidates[c("spot","pos0")]),]
    for (side in c("both","0","1")) {
      group <- if (side=="both") distinct else distinct[distinct$reverse==as.integer(side),]
      for (context in c("CH","CG")) {
        entries <- group[group$cg==(context=="CG"),]
        stopifnot(nrow(entries)>0L,all(entries$retained %in% 0:1))
        rows[[length(rows)+1L]] <- data.frame(age=lane$stage,chem=lane$channel,
          run=lane$run,gsm=lane$gsm,rule,strand=side,context,spots=2000000L,
          lambda_fragments=fragments,support=length(unique(entries$spot)),
          sites=length(unique(entries$pos0)),calls=nrow(entries),retained=sum(entries$retained),
          pct=100*mean(entries$retained),ordered_sha=rows_sha(entries$source_index+1L))
      }
    }
  }
  do.call(rbind,rows)
}
