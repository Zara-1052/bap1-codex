# 28_specificity/section_28l_quiet_signal.R
# How much of the apparent heterogeneity in quiet windows repeats on
# other dates, and does it disappear away from tested ub peaks?
# Unit: one placed window, then one chromosome or 1 Mb start bin.
# Inputs: 28a pooled denominators, 28d q01 primary windows and
# 22a 50 bp class and DiffBind overlays.
# Outputs: tables/*/probe/ window signals, tails, rank comparisons,
# chromosome means, all megabase means and the two extreme dozen.
# Working directory: research/R
# Rscript 28_specificity/section_28l_quiet_signal.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/decimal_input.R")
source("28_specificity/relative_signal.R")
source("28_specificity/heldout_effects.R")
root <- peak_result_dir("28_specificity","tables")
labels <- file.path(overlay_root,"labels")
releases <- c("corrected","fixed","local")
dir.create(file.path(root,"changes"),showWarnings=FALSE)
all_sets <- list()
for (release in releases) {
  out <- file.path(root,release,"probe")
  dir.create(out,showWarnings=FALSE)
  source <- if (release=="fixed") "corrected" else release
  dates <- readRDS(file.path(root,"pools",paste0(source,"_dates.rds")))
  dates$q01_shift <- reparse_decimal(data.frame(shift=dates$q01_shift))$shift
  x <- readRDS(file.path(root,release,"null/me3_q01_primary.rds"))

  # 28l.1  Use each window's abundance screen before scoring ----
  # This exploratory test does not require its parent domain to pass.
  # A and B use the chronological first and last two collections.
  n <- x[T>=10]
  pools <- date_matrices(n,dates)
  log_ratio <- region_change(pools$mut,pools$ctrl,dates)
  excess <- sweep(log_ratio,2L,dates$q01_shift,"-")
  n[,c("A","B"):=list(rowMeans(excess[,1:2]),rowMeans(excess[,3:4]))]
  n[,H:=B]
  print(n[1:3,.(peak,draw,chrom,start,end,T,A,B)])

  # 28l.2  Compare the physical span and the readable part ----
  # The up/down fractions cover all 50 bp bins. Genic content uses
  # only the two quiet classes in the denominator. Count invariant
  # tested regions separately to resolve the historical exclusion label.
  n[,c("span","mb"):=list(end-start,start%/%1000000L)]
  n[,qfrac:=quiet_bins*50/span]
  for (chr in unique(n$chrom)) {
    overlay <- readRDS(file.path(labels,paste0(chr,".rds")))
    rows <- n[chrom==chr,which=TRUE]
    left <- n$start[rows]%/%50L
    right <- n$end[rows]%/%50L
    bins <- function(keep) sum_ranges(c(0L,cumsum(keep)),left,right)
    width <- right-left
    genic <- bins(overlay$lab==1L)
    quiet <- genic+bins(overlay$lab==0L)
    stopifnot(all(quiet==n$quiet_bins[rows]))
    n[rows,c("f_up","f_down","f_genic","f_invariant"):=
         list(bins(overlay$ovl==1L)/width,bins(overlay$ovl==2L)/width,
              genic/pmax(quiet,1L),bins(overlay$ovl==3L)/width)]
  }
  n[,without_changed:=f_up==0 & f_down==0]
  n[,without_tested:=without_changed & f_invariant==0]
  measures <- c("f_up","f_down","f_genic","qfrac","T")
  ranks <- rbindlist(lapply(measures,function(field)
    data.table(measure=field,spearman_B=cor(n[[field]],n$B,method="spearman"),
                        spearman_A=cor(n[[field]],n$A,method="spearman"))))
  print(ranks)
  write_precise(n,file.path(out,"quiet_windows.tsv.gz"))
  write_precise(ranks,file.path(out,"rank_correlations.tsv"))

  # 28l.3  Recompute both thresholds inside each allowed population ----
  # The first exclusion is the one used in the original calculation.
  # The second also removes invariant peaks. No restriction here was
  # prespecified before looking at the quiet-window variability.
  populations <- list(all=n,without_changed=n[without_changed==TRUE],without_tested=n[without_tested==TRUE])
  results <- assignments <- list()
  for (population in names(populations)) {
    d <- populations[[population]]
    cutoff <- quantile_points(d$A,c(.05,.95))
    loss <- d$A<=cutoff[1L]
    gain <- d$A>=cutoff[2L]
    assignments[[population]] <- data.table(population,peak=d$peak,draw=d$draw,loss,gain)
    groups <- list(loss5=d[loss],gain5=d[gain],all=d)
    results[[population]] <- rbindlist(lapply(names(groups),function(group) {
      a <- groups[[group]]
      data.table(population,group,n=nrow(a),B=mean(a$B),
         any_up=mean(a$f_up>0),any_down=mean(a$f_down>0),genic=mean(a$f_genic),
         qfrac=mean(a$qfrac),T_median=median(a$T),low=cutoff[1L],high=cutoff[2L],
         all_AB=cor(d$A,d$B))
    }))
  }
  sets <- rbindlist(results)
  all_sets[[release]] <- cbind(release,sets)
  print(sets[,.(population,group,n,B,all_AB)])
  write_precise(sets,file.path(out,"quiet_tails.tsv"))
  write_precise(rbindlist(assignments),file.path(out,"quiet_groups.tsv.gz"))

  # 28l.4  Assign a window to the megabase containing its start ----
  # The original map averages windows equally, even when they share
  # genomic sequence. Keep bins with fewer than five windows visible.
  by_chr <- n[,.(mean=mean(B),size=.N),by=chrom][order(chrom)]
  by_mb <- n[,.(A=mean(A),B=mean(B),k=.N),by=.(chrom,mb)]
  by_mb[,c("AB","eligible"):=list((A+B)/2,k>=5)]
  enough <- by_mb[eligible==TRUE][order(AB)]
  extreme <- rbind(head(enough,12L),tail(enough,12L))
  region <- enough[,.(n=.N,correlation=cor(A,B))]
  print(region)
  write_precise(by_chr,file.path(out,"chromosome.tsv"))
  write_precise(by_mb,file.path(out,"megabase.tsv"))
  write_precise(extreme,file.path(out,"extremes.tsv"))
  write_precise(region,file.path(out,"spatial_agreement.tsv"))
  cat("Saved exploratory quiet comparisons in",out,"\n")
}
write_precise(rbindlist(all_sets),file.path(root,"changes/quiet_exclusion.tsv"))
