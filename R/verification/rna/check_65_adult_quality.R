# Rscript verification/rna/check_65_adult_quality.R (mariner_env).
source("verification/rna/adult_histone_checks.R")
for (name in c("mapq_autosomes.tsv","mapq_thresholds.tsv")) {
  check(read_adult(name),read_adult(name,review),paste(name,"all reference fields"),
       key=if (startsWith(name,"mapq_auto")) "run" else c("mark","sid","cutoff"))
}
libraries <- read_adult("libraries.tsv")
eligible <- readRDS(file.path(adult,"eligible_peaks.rds"))
changes <- read_adult("quality_changes.tsv.gz")
effects <- read_adult("boundary_effects.tsv")
all_peaks <- read_adult("autosome_peaks.tsv.gz")
lower <- read_adult("lower_cutoffs.tsv.gz")
# Recompute selection from the original Python maxima independently
# of the R interval sweep. The corrected rule compares the retained
# count to floor(total × (100 - percentage) / 100) and requires support.
rebuild <- function(x,cutoff,pct,scope,run) {
  f <- x[[paste0("q",cutoff)]]
  ratio <- 1-f/pmax(1L,x$q0)
  if (scope=="all") ratio[x$q0==0L] <- 0
  old <- ratio>=pct/100
  exact <- x$q0>0L & f<=floor(x$q0*(100-pct)/100)
  d <- abs(x$c5-x$q0)-abs(x$c5-f)
  calculate <- function(use) data.frame(n=sum(use),closer_all=sum(d[use]<0),
     closer_cut=sum(d[use]>0),tied=sum(d[use]==0),
     median_c5_over_all=median(x$c5[use]/x$q0[use]),median_c5_over_cut=median(x$c5[use]/pmax(1L,f[use])))
  a <- calculate(old)
  b <- calculate(exact)
  names(a) <- paste0("historical_",names(a))
  names(b) <- paste0("corrected_",names(b))
  expected <- data.frame(a,b,gained=sum(!old & exact),lost=sum(old & !exact),
      at_boundary=sum(x$q0>0 & f*100==x$q0*(100-pct)),no_maximum=sum(x$q0==0L))
  subset_rule <- function(z) z$run==run & z$cutoff==cutoff & z$percent==pct & z$scope==scope
  id <- paste(run,scope,cutoff,pct)
  check(effects[subset_rule(effects),names(expected)],expected,paste(id,"threshold"))
  use <- old!=exact
  observed <- changes[subset_rule(changes),]
  stopifnot(nrow(observed)==sum(use))
  if (any(use)) {
    expected <- data.frame(chrom=x$chrom[use],rs=x$rs[use],re=x$re[use],c5=x$c5[use],
         all=x$q0[use],filtered=f[use],historical=old[use],corrected=exact[use],gap=d[use])
    check(observed[names(expected)],expected,paste(id,"changed intervals"),key=c("chrom","rs","re"))
  }
}
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i,]
  run <- sample$run
  ref <- read_adult(paste0(run,".tsv.gz"),file.path(replay,sample$mark))
  r <- readRDS(file.path(adult,"pileups",paste0(run,".rds")))$maxima
  r$c4 <- r$auc
  r$c5 <- r$maxsig
  bed <- eligible[[paste(r$mark[1],r$sid[1],sep="_")]]
  stopifnot(setequal(r$line,bed$line))
  r$c6 <- bed$maxreg[match(r$line,bed$line)]
  r$c <- as.integer(sub("^chr","",r$chrom))
  r$q0 <- r$all_dup
  r$q30 <- r$all_dup_q30
  r$split <- r$n_pieces>1
  check(r[names(ref)],ref,paste(run,"regenerated source point maxima"))
  z <- all_peaks[all_peaks$run==run,]
  z$q0 <- z$all
  fields <- c("chrom","rs","re","c5","q0","q30")
  check(z[fields],ref[fields],paste(run,"all-autosome input"))
  for (pct in c(10L,20L,30L)) rebuild(ref,30L,pct,"all",run)
  if ("q1" %in% names(ref)) {
    z <- lower[lower$run==run,]
    z$q0 <- z$all
    keys <- c(fields,"q1","q2","q10")
    check(z[keys],ref[keys],paste(run,"all lower-cutoff heights"))
    for (cutoff in c(1L,2L,10L,30L)) rebuild(ref,cutoff,20L,"focused",run)
  }
}
stopifnot(nrow(changes)==sum(effects$gained+effects$lost),nrow(all_peaks)==600984L)
evidence("quality")
