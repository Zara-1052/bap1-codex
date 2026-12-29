# 24_scale/section_24i_density.R
# Are a few high-signal regions driving the difference from quiet chromatin?
# Unit: a unique gene or peak region, or a sampled 2,750 bp tile.
# Inputs: 24d region annotations, 24e1 registry and 24g matrices.
# Outputs: tables/density/ tail, decile and date comparisons and the
# assignments used for each scale, readability and overlap sensitivity.
# Working directory: research/R
# Rscript 24_scale/section_24i_density.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("24_scale/density_groups.R")
out <- file.path(peak_result_dir("24_scale","tables"),"density")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- fread("24_scale/tables/trace/version_hashes.tsv",colClasses=list(character="date"))
annotations <- readRDS(file.path(peak_result_dir("24_scale","tables"),"trace/eligibility.rds"))
matrices <- readRDS("24_scale/tables/regions/matrices.rds")
scales <- c("share_q30u","rnorm","depth_q30u")
dates <- sort(unique(libraries$date))
minimum <- 100L

# 24i.1  Remove the most intense regions before aggregating ----
# A few strong genes can move a sum far from the median gene. For the
# original diagnostic require both means positive, even for pooled sums.
tail_rows <- tail_groups <- assignments <- list()
for (s in names(matrices)) {
  for (sc in scales) {
    id <- paste(s,sc)
    d <- region_profile(s,sc,matrices,annotations,libraries)[ctrl>0 & mut>0]
    d[,log2FC:=log2(mut/ctrl)]
    d[,by_ctrl:=rank(-ctrl,ties.method="first")]
    d[,by_both:=rank(-(ctrl+mut),ties.method="first")]
    d[,ctrl_decile:=density_decile(ctrl,rank_first=TRUE)]
    report <- d[,.(set=s,scale=sc,n=.N,median_lfc=median(log2FC),
                   ratio_of_sums=ratio_of_sums(ctrl,mut))]
    for (cutoff in c(1L,5L)) {
      top_n <- floor(nrow(d)*cutoff/100)
      report[,(paste0("ctrl_share_top",cutoff,"pct")):=sum(d$ctrl[d$by_ctrl<=top_n])/sum(d$ctrl)]
      for (rule in c("by_ctrl","by_both")) {
        use <- d[[rule]]>top_n
        field <- paste0("ratio_of_sums_drop_top",cutoff,"pct_",rule)
        report[,(field):=ratio_of_sums(d$ctrl[use],d$mut[use])]
      }
    }
    tail_rows[[id]] <- report
    tail_groups[[id]] <- d[,.(set=s,scale=sc,n=.N,ctrl_mean_median=median(ctrl),
                   median_lfc=median(log2FC),ratio_of_sums=ratio_of_sums(ctrl,mut)),by=ctrl_decile]
    assignments[[id]] <- d[,.(set,index,by_ctrl,by_both,ctrl_decile)]
  }
}
tails <- rbindlist(tail_rows)
print(tails[set=="quietwin"])
write_precise(tails,file.path(out,"tail_check.tsv"))
write_precise(rbindlist(tail_groups),file.path(out,"tail_check_deciles.tsv"))
saveRDS(assignments,file.path(out,"tail_assignments.rds"))

# 24i.2  Compare different sets at similar mean density ----
# The first question used the control means that also enter the ratio.
# The alternate A density averages both genotypes, including outcomes.
# Both are exploratory. Section 24j separates selection and evaluation.
initial <- region_profile("me3late","share_q30u",matrices,annotations,libraries)
print(initial[1:5,.(chrom,start,end,nb,ctrl,mut,density=ctrl/nb,A=(ctrl+mut)/(2*nb))])

by_control <- by_both <- paired <- readable <- overlay <- list()
decile_members <- list()
for (s in c("me3late","me3ctrl")) {
  for (sc in scales) {
    id <- paste(s,sc)
    peaks <- region_profile(s,sc,matrices,annotations,libraries)
    tiles <- region_profile("quietwin",sc,matrices,annotations,libraries)
    combined <- rbindlist(list(me3=peaks,quiet=tiles),idcol="group")[ctrl>0 & mut>0]
    combined[,density:=ctrl/nb]
    combined[,dec:=density_decile(density)]
    ctrl_fit <- paired_density(combined)
    ctrl_fit[,density_median:=combined[,median(density),by=dec][order(dec)]$V1]
    setnames(ctrl_fit,c("dec","median_diff","ros_diff"),
             c("density_decile","median_diff_me3_minus_quiet","ros_diff_me3_minus_quiet"))
    by_control[[id]] <- cbind(me3_set=s,scale=sc,ctrl_fit)
    combined[,ctrl_decile:=dec]
    combined[,A:=(ctrl+mut)/(2*nb)]
    combined[,dec:=density_decile(A)]
    both_fit <- paired_density(combined)
    valid <- both_fit[n_me3>=minimum & n_quiet>=minimum,dec]
    setnames(both_fit,"dec","A_density_decile")
    by_both[[id]] <- cbind(me3_set=s,scale=sc,both_fit)
    # Average the log2 ratios over supported deciles with equal weights.
    # They are not weighted by the number of quiet tiles.
    supported <- combined[dec %in% valid]
    paired[[id]] <- rbindlist(lapply(dates,function(dt) {
      subjects <- date_signals(supported,dt,libraries)
      values <- cbind(supported[,.(dec,group)],subjects)
      cells <- values[,.(effect=ratio_of_sums(ctrl,mut)),by=.(dec,group)]
      m <- mean(cells[group=="me3",effect])
      q <- mean(cells[group=="quiet",effect])
      data.table(me3_set=s,scale=sc,date=dt,deciles=paste(valid,collapse=","),
                 ros_me3=m,ros_quiet=q,diff_me3_minus_quiet=m-q)
    }))

    # 24i.3  Could masked bases or tested H2AK119ub peaks cause the gap? ----
    # Rebuild pooled deciles with a readable-bin denominator for regions
    # at least 80% readable. The overlap check instead keeps the original
    # A boundaries and removes any tested peak after assigning deciles.
    combined[,readable_decile:=NA_integer_]
    if (s=="me3late") {
      combined[readable/nb>=.8,readable_decile:=density_decile((ctrl+mut)/(2*readable))]
      r <- combined[!is.na(readable_decile),.(n=.N,ros=ratio_of_sums(ctrl,mut)),by=.(readable_decile,group)]
      r <- dcast(r,readable_decile~group,value.var=c("n","ros"))
      r[,ros_diff_me3_minus_quiet:=ros_me3-ros_quiet]
      setnames(r,"readable_decile","A_density_per_readable_bin_decile")
      readable[[sc]] <- cbind(scale=sc,r)
      print(combined[,.(scale=sc,n=.N,up=mean(up),down=mean(down),invariant=mean(invariant),
                        retained=sum(!is.na(readable_decile))),by=group])
      tab <- data.table(scale=sc,A_density_decile=1:10)
      for (test in c("all","no_ub_peak")) {
        d <- if (test=="all") combined else combined[tested==FALSE]
        for (k in c("me3","quiet")) {
          result <- d[group==k,.(n=.N,ros=ratio_of_sums(ctrl,mut)),by=dec][match(1:10,dec)]
          result[is.na(n),n:=0L]
          tab[,(paste("n",k,test,sep="_")):=result$n]
          tab[,(paste("ros",k,test,sep="_")):=result$ros]
        }
      }
      overlay[[sc]] <- tab
    }
    decile_members[[id]] <- combined[,.(set,index,group,ctrl,mut,density,A,ctrl_decile,
                                         A_decile=dec,readable_decile,tested)]
  }
}
print(by_control[["me3late share_q30u"]])
write_precise(rbindlist(by_control),file.path(out,"density_match.tsv"))
write_precise(rbindlist(by_both),file.path(out,"density_match_A.tsv"))
write_precise(rbindlist(paired),file.path(out,"density_match_A_dates.tsv"))
write_precise(rbindlist(readable),file.path(out,"density_readable.tsv"))
write_precise(rbindlist(overlay),file.path(out,"quiet_overlay_check.tsv"))
saveRDS(decile_members,file.path(out,"density_assignments.rds"))
cat("Saved paired density studies in",out,"\n")
