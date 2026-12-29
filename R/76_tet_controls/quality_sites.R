# 76_tet_controls/quality_sites.R
# R1 and R2 matrices for TKO-only changes to base quality and order.
# The WT counts remain at Q20. Re-evaluate R1 availability under each
# rule before deciding to fall back to R2 at a strand.
source("76_tet_controls/window_weights.R")
rescan_root <- function() Sys.getenv("BAP1_TET_RESCAN",
            file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference/unfiltered"))
read_rescan <- function(chr,data) {
  rows <- strand_rows(data$dyad)
  channels <- lapply(pc_runs[1:2],function(run) read_npz(pc_file(chr,run,rescan_root())))
  choices <- list(q20=data[c("r1","r2")])
  for (tag in c("all","late","late_q20")) {
    alt <- list()
    for (mate in c("r1","r2")) {
      key <- paste(mate,tag,sep="_")
      counts <- list()
      for (j in 1:2) {
        x <- channels[[j]][[key]][rows, ,drop=FALSE]
        counts[[j]] <- cbind(n=x[,1]+x[,2],C=x[,2])
      }
      n <- data[[mate]]$n
      C <- data[[mate]]$C
      for (j in 1:2) {
        n[,j] <- counts[[j]][,"n"]
        C[,j] <- counts[[j]][,"C"]
      }
      alt[[mate]] <- list(n=n,C=C)
    }
    choices[[tag]] <- alt
  }
  choices
}

# The same raw measurements can be compared on the original overlap
# or on the subset where all late-read choices are also available.
# The remaining choices let eligibility change with the read policy.
quality_sets <- function(counts) {
  ok <- lapply(counts,function(z) shared_channels(z$n))
  if (any(ok$q20 & !ok$all)) stop("Lost an original Q20 dyad at ",which(ok$q20 & !ok$all)[1])
  list(fixed=list(index=which(ok$q20 & ok$late & ok$late_q20),rules=names(ok)),
       retained=list(index=which(ok$q20),rules=c("q20","all")),
       all=list(index=which(ok$all),rules="all"),
       late=list(index=which(ok$late),rules="late"),
       late_q20=list(index=which(ok$late_q20),rules="late_q20"))
}
# Equal mean across available controls after per-control clipping.
# If support is pooled, WT counts have already been added together.
quality_effects <- function(counts,selection,published,lab) {
  i <- selection$index
  values <- list(pub_h=published[i],ba_h=lab[i])
  for (name in selection$rules) {
    y <- observed_fractions(counts[[name]],i)
    for (mark in c("m","s","h")) {
      tk <- y[,paste0("obsTK_",mark)]
      wt <- y[,paste0("obsWT_",mark)]
      values[[paste0(name,"_",mark)]] <- tk-wt
      values[[paste0(name,"_tk_",mark)]] <- tk
    }
    values[[paste0(name,"_clip")]] <- y[,"obsTK_clip"]-y[,"obsWT_clip"]
  }
  if (all(c("q20","all") %in% selection$rules))
    values$all_minus_q20 <- values$all_h-values$q20_h
  if (length(selection$rules)==4L) {
    values$late_minus_q20 <- values$late_h-values$q20_h
    values$late_q20_minus_late <- values$late_q20_h-values$late_h
  }
  do.call(cbind,values)
}
