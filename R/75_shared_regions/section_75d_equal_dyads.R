# 75_shared_regions/section_75d_equal_dyads.R
# What if each measured dyad has equal weight across all intervals in its group?
# Unit: an individual dyad shared by the PC profiles, lab assays and raw libraries.
# Inputs: 74a group definitions, 75a counts, 70b tracks, 01b rates and 72a draws.
# Outputs: 75_shared_regions/tables/{reconciled_by_chrom,reconciled}.tsv.gz
# Working directory: research/R
# Rscript 75_shared_regions/section_75d_equal_dyads.R

suppressPackageStartupMessages(library(dplyr))
source("75_shared_regions/comparable_dyads.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
panels <- direct_windows()
windows <- split(panels,panels$chrom)
draws <- rbind(observed=rep(1,19L),pc_draws())
minimum <- 25L
interval_minimum <- 50L

# 1. Start from the common dyads again. In contrast to the equal
# regions of 75c, a dyad can contribute only once per group, and a
# center wins over any flank. Retain any dyad even if its nearest
# anchor has no measured flank. Use the original double-precision
# deposited-strand sums for this particular comparison.
reconcile <- function(chr) {
  data <- measured(chr)
  membership <- class_positions(data$pos,windows[[chr]])
  reference <- profile_fractions(profile_data(chr,data))
  published <- data.frame(pc_WT_h=reference[,"wt_h"],pc_TK_h=reference[,"tk_h"],
        pc_change_h=reference[,"tk_h"]-reference[,"wt_h"],
        pc_change_m=reference[,"tk_m"]-reference[,"wt_m"],
        pc_change_s=(reference[,"tk_m"]+reference[,"tk_h"])-(reference[,"wt_m"]+reference[,"wt_h"]),
        reference[,c("eC_h","eK_h","aC_h","aK_h")],
        ba_change_h=reference[,"aK_h"]-reference[,"aC_h"],
        ba_stage_h=reference[,"aC_h"]-reference[,"eC_h"])
  result <- list()
  for (mode in read_policies) {
    counts <- dyad_counts(raw_policy(data,mode))
    for (control in c("both","pool")) {
      support <- if (control=="both") "dyad6" else "dyad4_pool"
      raw <- choose_control(counts,control)
      keep <- which(shared_channels(raw$n))
      fraction <- observed_fractions(raw,keep)
      signed <- fraction[,"obsTK_h"]-fraction[,"obsWT_h"]
      projected <- fraction[,"obsTK_clip"]-fraction[,"obsWT_clip"]
      values <- cbind(as.matrix(published[keep, ]),raw_WT_h=fraction[,"obsWT_h"],
         raw_TK_h=fraction[,"obsTK_h"],raw_change_h=signed,
         raw_change_m=fraction[,"obsTK_m"]-fraction[,"obsWT_m"],
         raw_change_s=fraction[,"obsTK_s"]-fraction[,"obsWT_s"],
         extra_published=published$pc_change_h[keep]-signed,extra_projection=projected-signed,projected)
      position <- match(seq_along(data$pos),keep)
      for (name in names(membership)) {
        part <- membership[[name]]
        i <- position[part$index]
        i <- i[!is.na(i)]
        # Keep zeros only for empty sums. They receive zero weight.
        sums <- if (length(i)) rowsum(values[i, ,drop=FALSE],rep(1L,length(i)))[1, ] else
                              setNames(numeric(ncol(values)),colnames(values))
        result[[paste(mode,support,name)]] <- data.frame(mode,support,chrom=chr,group=part$group,
            window=part$window,common=length(part$index),n=length(i),as.list(sums))
      }
    }
  }
  cat(chr,length(result),"shared dyad summaries\n")
  bind_rows(result)
}
by_chrom <- parallel::mclapply(chromosomes,reconcile,mc.cores=workers,mc.preschedule=FALSE)
bad <- !vapply(by_chrom,is.data.frame,TRUE)
if (any(bad)) stop(chromosomes[which(bad)[1]]," ",by_chrom[which(bad)[1]])
totals <- bind_rows(by_chrom)
print(filter(totals,mode=="r1",support=="dyad6",chrom=="chr1",group=="pc_late"))
write_precise(totals,file.path(common_tables,"reconciled_by_chrom.tsv.gz"))

# 2. On exactly the same dyads, distinguish the entire discrepancy
# from the contribution of setting a negative H estimate to zero.
# Other processing, including control merging, can affect the remainder.
signals <- names(totals)[match("pc_WT_h",names(totals)):ncol(totals)]
average_dyads <- function(rows) {
  k <- match(rows$chrom,chromosomes)
  stopifnot(!anyNA(k),!anyDuplicated(k))
  count <- numeric(19L)
  count[k] <- rows$n
  den <- drop(draws %*% count)
  if (any(den==0L)) return(NULL)
  sums <- matrix(0,19L,length(signals),dimnames=list(NULL,signals))
  sums[k, ] <- as.matrix(rows[signals])
  list(value=100*(draws %*% sums)/den,n=den[1],blocks=sum(count>0))
}
example <- filter(totals,mode=="r1_or_r2",support=="dyad4_pool",group=="pc_late",window=="core")
print(average_dyads(example)$value[1, ])

# 3. A spatial difference uses two separately weighted sets. Require
# both to have observations in every draw. Display a point with
# 25 dyads and intervals only from 50 dyads and ten autosomes.
out <- list()
for (d in split(totals,list(totals$mode,totals$support,totals$group),drop=TRUE)) {
  data <- Filter(Negate(is.null),lapply(split(d,d$window),average_dyads))
  if (all(c("core","flank") %in% names(data))) {
    data$spatial <- list(value=data$core$value-data$flank$value,
               n=min(data$core$n,data$flank$n),blocks=min(data$core$blocks,data$flank$blocks))
  }
  for (win in names(data)) {
    entry <- data[[win]]
    if (entry$n<minimum) next
    ci <- matrix(NA_real_,length(signals),2L)
    if (entry$n>=interval_minimum && entry$blocks>=10L) ci <- chromosome_limits(entry$value[-1, ])
    out[[paste(d$mode[1],d$support[1],d$group[1],win)]] <- data.frame(mode=d$mode[1],support=d$support[1],
       group=d$group[1],window=win,n=entry$n,blocks=entry$blocks,signal=signals,
       value=entry$value[1, ],lo=ci[,1],hi=ci[,2],row.names=NULL)
  }
}
reconciled <- bind_rows(out)
print(filter(reconciled,mode=="r1_or_r2",support=="dyad4_pool",group=="pc_late",
             signal %in% c("pc_change_h","raw_change_h","extra_projection","ba_change_h")))
write_precise(reconciled,file.path(common_tables,"reconciled.tsv.gz"))
cat(nrow(reconciled),"dyad-weighted estimates in",common_tables,"\n")
