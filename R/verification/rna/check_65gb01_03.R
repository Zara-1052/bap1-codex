# From research/R   Rscript verification/rna/check_65gb01_03.R
source("verification/rna/gst_checks.R")
checks <- arrays <- list()
proof <- file.path(gst_replay,"pairs")

# Historical center assignment. Check every input coordinate, all
# twelve sets and the 136 discordant rows in the main comparison.
f <- read_results("feb",key)
f0 <- read4("centers.tsv.gz",proof)
arrays$chrom <- part4("center chromosome",f$seqnames,f0$chrom)
arrays$start <- part4("center start",(f$start+f$end)%/%2L-1L,f0$start)
arrays$end <- part4("historical center end",(f0$start+f$end)%/%2L,f0$end)
first <- read_gst("first_center_rule.tsv")
fixed <- read_gst("consensus_check.tsv")
changes <- read_gst("center_discrepancies.tsv.gz")
d <- subset(changes,samples=="all14" & minOverlap==2)
checks$original <- check_gst(old_runs,"consensus_check.tsv",first,c("samples","minOverlap"))
k <- match(paste(changes$samples,changes$minOverlap),paste(first$samples,first$minOverlap))
stopifnot(!anyNA(k),all(changes$historical_hits>0),all(changes$midpoint_hits==0),
   all(first$feb_centres_inside-fixed$feb_centres_inside==tabulate(k,nbins=nrow(first))))
# The direct sorted search is independent of the GenomicRanges
# calculation in 01b. Sum overlap indicators for every center.
consensus <- read_gst("adult_consensus.rds")
strict <- read_gst("overlap_consensus.rds")
status <- function(x) {
  j <- logical(nrow(f))
  for (chrom in unique(f0$chrom)) {
    a <- x[x$chrom==chrom,]
    b <- which(f0$chrom==chrom)
    first_base <- findInterval(f0$start[b],a$start)
    j[b] <- first_base>0 & f0$start[b]<c(-1L,a$end)[first_base+1L]
  }
  j
}
stats <- read_gst("strict_consensus_summary.tsv")
idx <- which(!status(consensus))
arrays$centers <- part4("corrected centers outside",idx-1L,d$feb_id)
arrays$strict <- part4("strict vs touching membership",status(strict),status(consensus))
gaps <- read_gst("gap_support.tsv")
strict_summary <- subset(gaps,gap== -1 & minOverlap==2)
arrays$strict_n <- part4("strict support",c(nrow(strict),sum(strict$in_aug)),
                          c(strict_summary$n,strict_summary$direct))
boundaries <- read_gst("touching_intervals.tsv")
arrays$aug <- part4("unmatched keys",do.call(paste,boundaries[1:3]),do.call(paste,read_gst("august_unmatched.tsv")))
stopifnot(all(boundaries$strict_support>=2L),all(boundaries$extra_left+boundaries$extra_right>0))
checks$origin <- check_gst(old_runs,"aug_region_origin.tsv",read_gst("aug_region_origin.tsv"),"candidate")
widths <- read_gst("candidate_widths.tsv")
arrays$width <- part4("archived BED rows, median and maximum width",as.numeric(t(widths[2:4])),
                      c(28245,280,4468,19757,248,4325))
logs <- function(name,verify=FALSE) {
  dir <- if (verify) "verify/logs" else "logs"
  readLines(file.path(old_runs,dir,paste0(name,".log")))
}
numbers <- function(x) as.numeric(unlist(regmatches(x,gregexpr("[0-9]+",x))))
previous <- grep("^merge distance",logs("aug_regions_extra"),value=TRUE)
extract <- function(x) {
  digits <- numbers(x)
  as.numeric(digits[c(1:4,6)])
}
extra <- subset(gaps,gap %in% c(100,250,500,1000) & minOverlap %in% c(2,3,4,5,7))
arrays$extra <- part4("20 alternative merge rules",
  as.numeric(t(extra[c("gap","minOverlap","n","exact","direct")])),as.numeric(vapply(previous,extract,numeric(5))))
original <- logs("aug_regions_filter")
lines <- grep("^gap ",original,value=TRUE)
for (line in lines) {
  x <- numbers(line)
  g <- subset(gaps,gap==x[1])
  arrays[[paste0("gap",x[1])]] <- part4(paste("gap",x[1]),
    c(g$n[g$minOverlap==1],g$n[g$minOverlap==2],g$direct[g$minOverlap==1]),x[c(2,4,5)])
}
rule <- subset(read_gst("peak_rules.tsv"),gap==1)
arrays$rules <- part4("historical width and support rules",as.numeric(t(rule[3:6])),
                      numbers(grep("^  rule",original,value=TRUE)))
profile <- subset(read_gst("aug_profile.tsv"),gap==1)
expected <- read.delim(file.path(old_runs,"results/aug_filter_profile.tsv"),check.names=FALSE)
for (state in c(FALSE,TRUE)) {
  rows <- profile[profile$kept==state,]
  col <- if(state) "True" else "False"
  arrays[[paste0("p",col)]] <- part4(paste("historical filter profile",col),as.numeric(t(rows[4:11])),
                             expected[[col]],1e-12)
}

# February and August statuses. Check per-region annotations, then
# discrete calls and rank/linear summaries with and without the mask.
checks$aug <- check_gst(old_runs,"aug_regions_feb_status.tsv.gz",read_gst("overlap_status.tsv.gz"),"aug_id",
      signs=c("aug_Fold","aug_dconc","feb_fold_mean","feb_dconc_mean","feb_fold_minfdr"),
      hits=c("aug_FDR","feb_fdr_min"))
states <- read_gst("run_overlap_states.tsv")
checks$states <- check_gst(old_runs,"run_overlap_states.tsv",states,c("set","direction","group"))
checks$changes <- check_gst(old_runs,"run_sign_concordance.tsv",read_gst("run_sign_concordance.tsv"),
       c("set","group","feb_statistic"),tol=1e-10)
checks$tested <- check_gst(old_runs,"feb_calls_by_aug_status.tsv",read_gst("feb_calls_by_aug_status.tsv"),
        c("feb_call","tested_in_aug"))
checks$restricted <- check_gst(old_runs,"feb_bh_in_aug.tsv",read_gst("feb_bh_in_aug.tsv"),"aug_region_state")
direction <- read_gst("adult_directions.tsv")
arrays$direction <- part4("all and autosomal directions",as.numeric(t(direction[c("up","down")])),
                         c(7686,1200,6483,1765,7571,1195,6418,1757))
arrays$sign <- part4("all and called concentration agreement",round(c(direction$agree[1:2],direction$among_called[1:2]),4),
                         c(.9743,.9923,1,1))
conc <- read_gst("feb_concentrations.tsv")
arrays$conc <- part4("concentration summary",round(as.numeric(t(conc[-1])),3),
          c(162977,2.401,.472,0,2.129,2.412,2.687,6.856,36538,3.534,.953,0,2.876,3.386,4.069,9.045))

# Cross-language pair and multiple-testing checks. Identify each pair
# by source file row indices before comparing the dimensions and q.
bh <- read_gst("restricted_p.rds")
edges <- read_gst("adult_overlap.rds")
review <- read_gst("overlap_coordinate_rules.tsv")
by_mapping <- read_gst("bh_by_mapping.tsv")
for (rule in c("closed","direct","padded")) {
  ref <- read4(paste0(rule,".tsv.gz"),proof)
  current <- if(rule=="direct") bh$review else bh$complete
  obs <- current$links[c("feb_id","aug_id","bp")]
  if (rule=="padded") {
    a <- edges$aug[current$links$a,]
    f <- edges$feb[current$links$f,]
    obs$bp <- pmin(f$end,a$end+1L)-pmax(f$start,a$start-1L)
  }
  checks[[rule]] <- compare_sheet(obs,ref[names(obs)],paste("all edges",rule),c("feb_id","aug_id"))
  if (rule!="padded") {
    q <- current$q[match(ref$feb_id,bh$feb_id)]
    arrays[[rule]] <- part4(paste("restricted q",rule),q,ref$q,1e-8,relative=TRUE,cut=.05)
  }
  if (rule=="closed") {
    checks$first <- compare_sheet(bh$first$links[names(obs)],ref[ref$first,names(obs)],
                     "Historical first pair",c("feb_id","aug_id"))
  }
}
columns <- c("feb","feb_outside","feb_inside","aug","aug_untested","aug_same",
   "aug_opposite","aug_tested_without_same","aug_no_same","shared_pairs","opposite_pairs")
observed <- subset(review,test!="closed")[columns]
arrays$pad <- part4("v_g2_overlap without and with padding",as.numeric(t(observed)),c(
  7571,2666,4905,6418,10,4803,0,1605,1615,5534,0,
  1195,406,789,1757,3,726,0,1028,1031,5534,0,
  7571,2665,4906,6418,10,4803,0,1605,1615,5535,0,
  1195,406,789,1757,3,726,0,1028,1031,5535,0))
audit <- subset(by_mapping,mapping=="direct" & aug_region_state!="Aug not called")
arrays$bh <- part4("v_g2_bh restricted calls",
    as.numeric(t(audit[c("n_feb","n_regions","same","same_restricted")])),
    c(36534,1754,726,1074,36534,6408,4803,5403))
print(stats)
finish_gst(checks,"b01_03")
finish_arrays(arrays,"b01_03_details")
