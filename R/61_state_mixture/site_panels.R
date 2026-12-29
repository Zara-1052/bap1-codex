# 61_state_mixture/site_panels.R
# Site eligibility, biological group definitions and atlas marker ranking.
# Functions take one site per row. Keep one-based indices inside R, then
# retain the original zero-based source and autosomal IDs in saved tables.
modes <- c("main","wide","buffer","partial","distant")
series <- c("F","M","both")
screens <- c("11","22")
state_pairs <- list(c("P14mat","P63mat"),c("P14diff","P63mat"),c("P14diff","P14mat"),
                    c("P07mat","P14mat"),c("P07mat","P63mat"),c("P07diff","P14diff"),
                    c("P07pro","P63mat"),c("P07pro","P07mat"))
target_pairs <- list(c("R_gain","R_below"),c("RD_gain","RD_below"),
  c("G_both","G_neither"),c("GD_both","GD_neither"),c("L_acloss","L_rest"),
  c("LD_acloss","LD_rest"),c("G_all","L_all"),c("G_both","L_acloss"),
  c("G_acloss","G_rest"),c("L_both","L_neither"))

# The wide sensitivity changes the source-to-atlas distance only.
eligible_sites <- function(x,mode) {
  stopifnot(mode %in% modes)
  keep <- switch(mode,buffer=x$clean & x$visible75==651L,
                      partial=x$clean & x$visible>=451L,x$clear)
  away <- x$nearest_target>if (mode=="distant") 10000L else 5000L
  list(keep=keep,anchor=keep & away,limit=if (mode=="wide") 500L else 250L)
}

# "Both" and "neither" refer to adult mutant H3K4me3 and RING1B increases.
# H3K27ac loss is a separate mark. Its positive and negative labels can
# overlap the previous comparison, so it has its own complement ("rest").
source_groups <- function(y,kind,code) {
  groups <- list()
  where <- list(all=rep(TRUE,nrow(y)),D=y$distal)
  if (kind=="tiles") {
    direction <- list(G=y[[paste0("gain",code)]],L=y[[paste0("loss",code)]])
    marks <- list(all=rep(TRUE,nrow(y)),both=y$flag_both,neither=y$flag_neither,
                  acloss=y$flag_ac_loss,rest=!y$flag_ac_loss)
  } else {
    direction <- list(R=10*y$early+y$late==as.integer(code))
    marks <- list(gain=y$group=="R_gain",below=y$group=="R_below")
  }
  for (d in names(direction)) for (region in names(where)) {
    selected <- direction[[d]] & where[[region]]
    prefix <- paste0(d,if (region=="D") "D" else "","_")
    for (tag in names(marks)) groups[[paste0(prefix,tag)]] <- selected & marks[[tag]]
  }
  groups
}
blocks25 <- function(d) length(unique(paste(d$chrom,d$center%/%25000L)))

# Multiple nominated centers can point at the same CRE. Choose its closest
# source first, then read the mark flags. This preserves disjoint comparisons.
assign_elements <- function(x,y,kind,mode,code) {
  rule <- eligible_sites(x,mode)
  masks <- source_groups(y,kind,code)
  use <- Reduce("|",masks)
  i <- match(y$cre_order,x$order)
  distance <- y$cre_distance
  stopifnot(!anyNA(i),all(x$chrom[i]==y$chrom),all(abs(x$center[i]-y$center)==distance))
  close <- use & distance<=rule$limit
  shared <- close & rule$keep[i]
  candidates <- which(shared)
  priority <- order(i[candidates],distance[candidates],y$center[candidates],method="radix")
  sorted <- candidates[priority]
  retained <- sorted[!duplicated(i[sorted])]
  keep <- seq_len(nrow(y)) %in% retained
  stopifnot(!any(rule$anchor[i[keep]]))
  mapping <- data.frame(mode=mode,split=code,source=kind,row=which(use)-1L,cre=i[use]-1L,
                        distance=distance[use],close=close[use],visible=shared[use],kept=keep[use])
  ids <- lapply(masks,function(flag) sort(i[flag & keep]))
  support <- lapply(names(masks),function(key) {
    flag <- masks[[key]]
    z <- x[ids[[key]],]
    data.frame(mode=mode,split=code,name=key,source=kind,total=sum(flag),any_atlas=sum(flag & close),
      visible=sum(flag & shared),excluded_many=sum(flag & shared & !keep),number=nrow(z),
      total_25kb=blocks25(y[flag,]),element_25kb=blocks25(z),near_tss=sum(z$tss_distance<=2000),
      max_dist=rule$limit)
  })
  list(mapping=mapping,support=do.call(rbind,support),ids=ids)
}

# Sum the female and male library counts before computing any relative value.
# Fine profiles are ordered by their actual labels, which follow the state table.
reference_counts <- function(sex,elements,states,counts,quarters,fine) {
  peak <- elements$order+1L
  stopifnot(all(colnames(counts)[states$row+1L]==states$key_id))
  combine <- function(mat,name,ref_sex) {
    selected <- sex=="both" | ref_sex==sex
    vapply(unique(name),function(group) {
      j <- which(selected & name==group)
      stopifnot(length(j)==if (sex=="both") 2L else 1L)
      rowSums(mat[peak,j,drop=FALSE])
    },numeric(length(peak)))
  }
  main <- combine(counts[,states$row+1L],states$state,states$Sex)
  detailed <- combine(fine,paste0(quarters$level,"Q",quarters$quarter),quarters$Sex)
  stopifnot(identical(colnames(main),state_names))
  for (level in unique(quarters$level)) {
    stopifnot(all(main[,level]==rowSums(detailed[,paste0(level,"Q",1:4)])))
  }
  cbind(main,detailed)
}

# Marker ranking uses one reference series and no mutant data. At a tied
# boundary retain the first atlas rows in genomic order.
rank_markers <- function(x,reference,anchor,n=500L) {
  i <- which(anchor)
  counts <- reference[i,state_names]
  v <- sweep(counts,2,colMeans(counts),"/")
  best <- function(score,allowed=rep(TRUE,length(i))) {
    pool <- which(allowed)
    stopifnot(length(pool)>=n)
    high <- pool[order(-score[pool],method="radix")[seq_len(n)]]
    sort(i[high])
  }
  panels <- list()
  # The three bins of comparator weight are 40%, 20% and 40% before
  # removing the tested state and renormalizing the remaining weights.
  for (state in state_names) {
    w <- setNames(c(.4,rep(.2/8,8L),rep(.4/10,10L)),state_names)
    w[state] <- 0
    score <- v[,state]/(.5+as.vector(v%*%(w/sum(w))))
    first <- best(score)
    panels[[paste0("specific/",state)]] <- first
    panels[[paste0("bright/",state)]] <- best(score,v[,"P63mat"]>=1 & !i %in% first)
    panels[[paste0("distal/",state)]] <- best(score,x$primary[i])
  }
  for (pair in state_pairs) {
    score <- (v[,pair[1]]+.5)/(v[,pair[2]]+.5)
    panels[[paste0("pair/",paste(pair,collapse="_vs_"))]] <- best(score)
    panels[[paste0("pair/",paste(rev(pair),collapse="_vs_"))]] <- best(1/score)
  }
  # Concordant granule markers span four baseline bands in mature granule cells.
  log_signal <- log2(v[,granule_states]+.5)
  sd_population <- sqrt(rowMeans((log_signal-rowMeans(log_signal))^2))
  band <- findInterval(v[,"P63mat"],c(0,.3,1,3))-1L
  for (j in 0:3) panels[[paste0("similar/G",j)]] <- best(-sd_population,band==j)
  panels
}

# The archived panel ID and the entries in ordered_ids are both zero-based.
describe_panel <- function(x,mode,kind,name,i,arm="fixed",split="none") {
  stopifnot(length(i)>0L,!anyDuplicated(i),all(i>0L & i<=nrow(x)))
  i <- sort(i)
  d <- x[i,]
  data.frame(mode=mode,kind=kind,name=name,arm=arm,split=split,number=nrow(d),
    n_chr=length(unique(d$chrom)),positions_25kb=blocks25(d),avg_gc=mean(d$gc)/501,
    avg_cg=mean(d$cg),coding_proximal=mean(d$tss_distance<=2000),isolated_1kb=mean(d$nearby_peak>1000),
    distal=mean(d$primary),closest_target=min(d$nearest_target),ordered_ids=I(list(i-1L)))
}

# A panel may share elements with other panels. Each included element
# contributes once to the raw count for the current panel.
panel_selector <- function(p,n_elements) {
  s <- Matrix::sparseMatrix(i=rep(seq_len(nrow(p)),p$number),
    j=unlist(p$ordered_ids,use.names=FALSE)+1L,x=1,dims=c(nrow(p),n_elements))
  stopifnot(all(Matrix::rowSums(s)==p$number))
  s
}
panel_scaling <- function(p,totals) {
  denominator <- which(p$kind=="denominator")
  j <- denominator[match(p$mode,p$mode[denominator])]
  mean_count <- totals/p$number
  list(denom=j-1L,relative=mean_count/mean_count[j,,drop=FALSE])
}
