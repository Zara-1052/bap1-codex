# 26_background/section_26f_pure_background.R
# If every quiet read were nonspecific, would the domain signal change?
# Unit: one adult library, pooled genotype, date or numbered pair.
# Inputs: 25a territory and 25d H2AK119ub and H3K27me3 midpoint counts.
# Outputs: tables/pure/ domain signal per background read, alternative
# pooling rules, exact and approximate log effects and parameter grids.
# Working directory: research/R
# Rscript 26_background/section_26f_pure_background.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("23_peak_coordinates/full_peak_definition.R")
root <- if (workbook_start) file.path(overlay_root,"assays") else "25_assays/tables"
values <- peak_result_dir("26_background")
out <- file.path(values,"pure")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Only total readable and the three original domain classes enter here.
territory <- fread("25_assays/tables/territory.tsv",integer64="double")[chrom=="autosomes"]
counts <- readRDS(file.path(root,"all_counts.rds"))[
    stage=="adult" & version=="full" & mark %in% c("ub","me3")]
tD <- territory$me3_only/territory$readable_bins
tU <- (territory$quiet_genic+territory$quiet_inter)/territory$readable_bins

# 26f.1  Infer the background fraction from the aggregate quiet share ----
# D means H3K27me3-only domains. U means the union of quiet genomic bins.
# If all quiet reads are background proportional to territory, b = sU/tU.
# Signal above that expectation per quiet read (X) differs from signal
# per background read (Y) by the same factor tU in each genotype.
counts[,s_D:=me3_only/readable_total]
counts[,s_U:=(quiet_genic+quiet_inter)/readable_total]
counts[,b_pure:=s_U/tU]
counts[,X:=(s_D-s_U*tD/tU)/s_U]
counts[,Y:=s_D/b_pure-tD]
stopifnot(max(abs(counts$X*tU-counts$Y))<1e-14)
print(counts[,.(library,date,genotype,s_D,s_U,b_pure,X,Y)])
write_precise(counts,file.path(out,"background_libraries.tsv.gz"))

# 26f.2  Compare the order of pooling and transformation ----
# A pooled count gives larger libraries more influence. A mean of ratios
# and a ratio of means can have different signs near zero.
domain_y <- function(domain,quiet) domain/(quiet/tU)-tD
pool_libraries <- function(d) {
  sum_counts <- d[,.(s_D=sum(me3_only)/sum(readable_total),
                     s_U=sum(quiet_inter+quiet_genic)/sum(readable_total)),by=.(cond=genotype)]
  mean_shares <- d[,.(s_D=mean(s_D),s_U=mean(s_U)),by=.(cond=genotype)]
  dates <- d[,.(s_D=exp(mean(log(s_D))),s_U=exp(mean(log(s_U)))),by=.(cond=genotype,date)]
  by_date <- dates[,.(s_D=mean(s_D),s_U=mean(s_U)),by=cond]
  combined <- rbindlist(list(summed_counts=sum_counts,mean_shares=mean_shares,
                 date_geomean_shares_then_mean=by_date),idcol="pooling")
  combined[,c("Y","b"):=list(domain_y(s_D,s_U),s_U/tU)]
  combined[,X:=Y/tU]
  ratios <- d[,.(pooling="mean_library_metric",s_D=NA_real_,s_U=NA_real_,
                  X=mean(X),Y=mean(Y),b=mean(b_pure)),by=.(cond=genotype)]
  rbind(combined,ratios,use.names=TRUE)
}
ub <- counts[mark=="ub"]
pooled <- pool_libraries(ub)
print(pooled)
write_precise(pooled,file.path(out,"background_pooled.tsv"))
pure <- pooled[pooling=="mean_shares",.(genotype=cond,b_pure_background=b,domain_signal_per_background_read=Y)]
print(pure[,log2(domain_signal_per_background_read[genotype=="mut"]/
                 domain_signal_per_background_read[genotype=="ctrl"])])
write_precise(pure,file.path(out,"background_reference.tsv"))
sweep <- fread(file.path(values,"igg/igg_background_sweep.tsv"))
cat("In the equal-fraction IgG sweep, quiet change never exceeds domain change",
    all(sweep$quiet<=sweep$me3_only+1e-9),"\n")

# 26f.3  Keep complete collections together ----
contrast <- function(x,mut) mean(log2(x[mut]))-mean(log2(x[!mut]))
summarize_group <- function(y,domain,quiet,genotype) {
  mut <- genotype=="mut"
  list(n_ctrl=sum(!mut),n_mut=sum(mut),Y_ctrl=exp(mean(log(y[!mut]))),Y_mut=exp(mean(log(y[mut]))),
       log2_change=contrast(y,mut),dlog2_sD=contrast(domain,mut),dlog2_sU=contrast(quiet,mut))
}
by_date <- ub[,summarize_group(Y,s_D,s_U,genotype),by=.(unit=paste("date",date))]
by_pair <- ub[,summarize_group(Y,s_D,s_U,genotype),by=.(unit=paste0("pair ",number," (",date,")"))]
fields <- c("log2_change","dlog2_sD","dlog2_sU")
units <- rbindlist(list(by_date,by_pair,
   cbind(unit="mean of 4 dates",by_date[,lapply(.SD,mean),.SDcols=fields]),
   cbind(unit="mean of 6 pairs",by_pair[,lapply(.SD,mean),.SDcols=fields])),fill=TRUE)
units[,approx_dsD_minus_dsU:=dlog2_sD-dlog2_sU]
write_precise(units,file.path(out,"background_units.tsv"))
# A second date estimate averages the shares before transforming.
for (assay_id in c("ub","me3")) {
  d <- counts[mark==assay_id]
  combined <- pool_libraries(d)[pooling %in% c("mean_shares","summed_counts")]
  other <- d[,.(domain=mean(s_D),quiet=mean(s_U)),by=.(date,cond=genotype)]
  other[,Y:=domain_y(domain,quiet)]
  changes <- other[,.(estimate=log2(Y[cond=="mut"]/Y[cond=="ctrl"])),by=date]
  print(changes[,.(assay=assay_id,n=.N,mean=mean(estimate),sd=sd(estimate),se=sd(estimate)/sqrt(.N))])
  test <- combined[,.(Y_ctrl=Y[cond=="ctrl"],Y_mut=Y[cond=="mut"],
                     log2_mut_over_ctrl=log2(Y[cond=="mut"]/Y[cond=="ctrl"])),by=pooling]
  test[pooling=="mean_shares",pooling:="mean_of_library_shares"]
  test <- rbind(test,data.table(pooling="date_paired_mean",Y_ctrl=NA_real_,Y_mut=NA_real_,
                               log2_mut_over_ctrl=mean(changes$estimate)))
  write_precise(test,file.path(out,paste0(assay_id,"_adult_background.tsv")))
  write_precise(changes,file.path(out,paste0(assay_id,"_date_changes.tsv")))
}

# 26f.4  Allow each genotype its own background fraction ----
# Under this model a nonnegative signal in the aggregate quiet class
# requires b <= sU/tU. A domain's own background contribution means
# that ignoring subtraction can change the estimated log ratio.
at_fraction <- function(sc,sm,bc,bm) {
  exact <- log2((sm/bm-tD)/(sc/bc-tD))
  ratio_term <- log2(bc/bm)
  first_order <- log2(sm/sc)+ratio_term
  data.table(b_ctrl=bc,b_mut=bm,exact,first_order,error=exact-first_order,ratio_term)
}
# The first, archived parameter grid began at .02 with 60 points. The
# later audit used .1 with 50 points, and the verifier used 200 points.
# Vary the two background fractions independently over the specified
# interval. Retain every point, including both endpoints.
background_grid <- function(sc,sm,bc,bm,lower,n) {
  at_fraction(sc,sm,rep(seq(lower,bc,length.out=n),each=n),
              rep(seq(lower,bm,length.out=n),times=n))
}
points <- list()
for (scheme in c("mean_shares","summed_counts")) {
  a <- pooled[pooling==scheme]
  sc <- a[cond=="ctrl",s_D]
  sm <- a[cond=="mut",s_D]
  bc <- a[cond=="ctrl",b]
  bm <- a[cond=="mut",b]
  grid <- background_grid(sc,sm,bc,bm,.1,50L)
  grid[,pooling:=scheme]
  write_precise(grid,file.path(out,paste0("background_algebra_grid_",scheme,".tsv.gz")))
  print(grid[abs(ratio_term)<=.05,.(scheme,minimum=min(exact),maximum=max(exact))])
  if(scheme=="summed_counts") {
    first <- background_grid(sc,sm,bc,bm,.02,60L)
    first[,ratio_bin:=round(ratio_term*10)/10]
    spread <- first[,.(min=min(exact),max=max(exact),count=.N,spread=diff(range(exact))),by=ratio_bin]
    write_precise(first,file.path(out,"first_grid.tsv.gz"))
    write_precise(spread,file.path(out,"first_spread.tsv"))
  }
  z <- at_fraction(sc,sm,c(bc,bc,.6,.4,.2,.05,.6,.4),c(bm,bc,.6,.4,.2,.05,.4,.6))
  z[,pooling:=scheme]
  z[,point:=c("pure background (b = s_U/t_U)","equal b at ctrl bound","equal b = 0.6",
              "equal b = 0.4","equal b = 0.2","equal b = 0.05",
              "b_ctrl = 0.6, b_mut = 0.4","b_ctrl = 0.4, b_mut = 0.6")]
  z[,c("dlog2_sD","bg_frac_in_domain_ctrl","bg_frac_in_domain_mut"):=
      list(log2(sm/sc),b_ctrl*tD/sc,b_mut*tD/sm)]
  points[[scheme]] <- z
}
write_precise(rbindlist(points),file.path(out,"background_algebra_points.tsv"))
for (assay_id in c("ub","me3")) {
  d <- pool_libraries(counts[mark==assay_id])[pooling=="mean_shares"]
  sc <- d[cond=="ctrl",s_D]
  sm <- d[cond=="mut",s_D]
  bc <- d[cond=="ctrl",b]
  bm <- d[cond=="mut",b]
  detailed <- background_grid(sc,sm,bc,bm,.1,200L)
  print(detailed[,.(assay=assay_id,minimum=min(error),maximum=max(error),
                    maximum_within_0.6=max(abs(error[abs(ratio_term)<=.6])))])
  write_precise(detailed,file.path(out,paste0(assay_id,"_verification_grid.tsv.gz")))
}
cat("Saved conditional background estimates and sensitivity grids in",out,"\n")
