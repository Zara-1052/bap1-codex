# 28_specificity/section_28c_sample_quiet_windows.R
# How much heterogeneity is observed in quiet DNA at a comparable
# number of molecules? Compare length-matched and density-scaled windows.
# Unit: one placed window linked to a specific peak and random draw.
# Inputs: 28a–b pooled measurements and readable widths.
# Outputs: per-release tables/*/placement/ sampled coordinates, sampling
# decisions, coverage, and the earlier float32-width reconstruction.
# Working directory: research/R
# Rscript 28_specificity/section_28c_sample_quiet_windows.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_specificity/relative_signal.R")
source("28_specificity/quiet_windows.R")
root <- peak_result_dir("28_specificity","tables")
pools <- file.path(root,"pools")
index <- fread(file.path(pools,"bin_index.tsv"))
displaced <- readRDS(file.path(pools,"displaced_bins.rds"))
releases <- c("corrected","local","global","float32","width_only")
selected_release <- Sys.getenv("BAP1_QUIET_RELEASE")
if (nzchar(selected_release)) releases <- intersect(releases,strsplit(selected_release,",",fixed=TRUE)[[1L]])
stopifnot(length(releases)>0L)
spaces <- c("q01","q0")
universes <- c("me3","ub")
draws <- 3L

# 28c.1  One quiet run must be able to supply every requested bin ----
# An unreadable gap can separate two eligible bins in the same run.
# Coordinates span that gap. It contributes neither coverage nor width.
# Allocate in compressed space so no physical peak or exclusion is crossed.
for (release in releases) {
  out <- file.path(root,release,"placement")
  dir.create(out,showWarnings=FALSE)
  summaries <- report <- list()
  for (type in spaces) {
    cat(format(Sys.time()),release,type,"building valid starts\n")
    quiet <- quiet_space(pools,index,displaced,release,type)
    report[[type]] <- cbind(space=type,quiet$stats)
    print(quiet$stats[,.(eligible=sum(bins),compressed_runs=sum(runs),
             consecutive_runs=sum(uninterrupted),mean_run_bp=sum(bins)*50/sum(uninterrupted))])

    # 28c.2  Replicate the domain sample, partition the larger ub sample ----
    # The scale k matches mean fragment density in the full universe.
    # A same-width alternative instead uses k=1. All four dates enter
    # the sizing step even when a later response is measured on two.
    for (kind in universes) {
      intervals <- readRDS(file.path(root,release,paste0("peaks_",kind,".rds")))
      total <- sum(as.matrix(intervals[,grep("^[cm]_[0-9]",names(intervals)),with=FALSE]))
      peak_bp <- sum(intervals$readable_bp)
      k <- (total/peak_bp)/quiet$density
      number <- nrow(intervals)
      rng <- np$random$default_rng(11L+50L*(kind=="ub"))
      partition <- if(kind=="ub") as.integer(reticulate::py_to_r(rng$permutation(as.integer(number))))%%draws else NULL
      windows <- list()
      cat(format(Sys.time()),kind,type,"density ratio",sprintf("%.12f",k),"\n")
      for (draw in 0:(draws-1L)) {
        ids <- if (kind=="me3") seq_len(number) else which(partition==draw)
        seed <- draw*1000L+if(type=="q0")7L else 3L
        seed <- seed+50L*(kind=="ub")
        windows[[draw+1L]] <- sample_windows(quiet,index,intervals$readable_bp[ids],k,ids,draw,seed,"primary",kind)
        cat("Primary draw",draw,sum(windows[[draw+1L]]$placed),"placed of",length(ids),"\n")
      }
      seed <- 99L+50L*(kind=="ub")+7L*(type=="q0")
      windows[[draws+1L]] <- sample_windows(quiet,index,intervals$readable_bp,1,seq_len(number),0L,seed,"samewidth",kind)
      records <- rbindlist(windows)
      records[,space:=type]
      key <- paste(kind,type,sep="_")
      summaries[[key]] <- records[,.(targets=.N,placed=sum(placed),rejected=sum(!placed),
               total_tries=sum(attempts),occupied_bins=sum(quiet_bins[placed])),by=.(space,kind,draw,seed)]
      summaries[[key]][,c("universe","density_ratio","quiet_bp","exact_quiet_bp","peak_bp","peak_fragments"):=
                list(intervals$set[1L],k,quiet$area,quiet$exact_area,peak_bp,total)]
      summaries[[key]][,universe:=ifelse(universe=="me3","me3","ub")]
      saveRDS(records,file.path(out,paste0(key,".rds")))
      write_precise(records,file.path(out,paste0(key,".tsv.gz")))
    }
    rm(quiet)
    gc(verbose=FALSE)
  }
  write_precise(rbindlist(report),file.path(out,"quiet_runs.tsv"))
  write_precise(rbindlist(summaries),file.path(out,"support.tsv"))
  cat("Saved selected starts and exclusions in",out,"\n")
}
