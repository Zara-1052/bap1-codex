# 69_granule_dna/endpoint_counts.R
# The event labels use zero-based mate and base-window numbers.
# Candidate selection must precede choosing a copy of the molecule.
granule_rules <- function(events) {
  all <- rep(TRUE,nrow(events))
  with(events,list(main=all,r1=mate==0L,r2=mate==1L,earliest=block<2L,latest=block>=2L,
                   lane1=lane==1L,lane2=lane==2L,long=length>=250L & length<=600L,
                   short=length<250L,high_quality=quality>=30L,last_copy=all))
}

# Within an autosome, site, side, offset and length specify the CpG
# and fragment ends. This reproduces the high 53 bits of the packed
# word without representing the entire 64-bit integer as a double.
endpoint_id <- function(events) {
  with(events,((pos*2+reverse)*1024+offset)*1024+length)
}
choose_copy <- function(key,eligible,last=FALSE) {
  candidates <- which(eligible)
  candidates[!duplicated(key[candidates],fromLast=last)]
}

# One counter for T and one for C on each physical strand. Each selected
# event adds exactly one observation. Unmeasured strands have two zeroes.
dyad_counts <- function(x,ids,n) {
  slot <- (x$site[ids]-1L)*2L+x$reverse[ids]
  bins <- tabulate(2L*slot+x$retained[ids]+1L,nbins=4L*n)
  counts <- aperm(array(bins,c(2L,2L,n)),c(3,2,1))
  dimnames(counts) <- list(NULL,c("plus","minus"),c("T","C"))
  stopifnot(sum(counts)==length(ids),sum(counts[,,"C"])==sum(x$retained[ids]))
  counts
}

# A second formulation on chr19 uses literal oriented fragment bounds
# instead of the packed key. Two different forward C positions can be
# measured on the same molecule and remain different observations.
literal_endpoints <- function(x,size) {
  pos <- ifelse(x$reverse==0L,x$pos,size-2L-x$pos)
  data.frame(pos=x$pos,reverse=x$reverse,left=pos-x$offset,right=pos-x$offset+x$length)
}
support_record <- function(counts) {
  n <- counts[,,"T"]+counts[,,"C"]
  stopifnot(max(n)<65536L)
  data.frame(unique_calls=sum(n),retained=sum(counts[,,"C"]),plus=sum(n[,"plus"]),
             minus=sum(n[,"minus"]),measured=sum(rowSums(n)>0L),
             paired=sum(n[,"plus"]>0L & n[,"minus"]>0L),max_depth=max(n),sites=nrow(n))
}

# Save small fingerprints of the ordered event, candidate and selected
# record sequences. Row numbers are zero-based in these fingerprints.
rows_sha <- function(i) paste0(openssl::sha256(writeBin(i-1L,raw(),size=4L,endian="little")))
count_preparation <- function(chr,stage,chem,x,size,sites) {
  masks <- granule_rules(x)
  key <- endpoint_id(x)
  event_sha <- paste0(openssl::sha256(pack_granule(x)))
  rules <- names(masks)
  result <- array(0L,c(length(rules),sites,2L,2L),
                  dimnames=list(rules,NULL,c("plus","minus"),c("T","C")))
  details <- fingerprints <- list()
  for (rule in rules) {
    eligible <- masks[[rule]]
    ids <- choose_copy(key,eligible,last=rule=="last_copy")
    if (chr=="chr19" && rule=="main") {
      bounds <- literal_endpoints(x,size)
      stopifnot(identical(ids,which(!duplicated(bounds))))
    }
    line <- dyad_counts(x,ids,sites)
    result[rule,,,] <- line
    info <- data.frame(chrom=chr,stage,chem,rule)
    details[[rule]] <- data.frame(info,all_target_events=nrow(x),selected_raw=sum(eligible),support_record(line))
    fingerprints[[rule]] <- data.frame(info,events_sha=event_sha,candidate_sha=rows_sha(which(eligible)),
                                      selected_sha=rows_sha(ids))
  }
  list(counts=result,details=do.call(rbind,details),choices=do.call(rbind,fingerprints))
}
