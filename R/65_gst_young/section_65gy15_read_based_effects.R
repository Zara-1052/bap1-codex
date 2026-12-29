# 65_gst_young/section_65gy15_read_based_effects.R
# Does the same-date adult versus P12 comparison persist with aligned-end counts?
# Unit    A library's log2 share or ratio relative to weak-evidence adult peaks.
# Inputs  65gy04 paired-end counts, autosomal totals and original August labels.
# Outputs 65_gst_young/tables/ fc_effects.tsv, fc_assignments.tsv.gz,
#         fc_shares.rds and samerun_aggregate.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_young/section_65gy15_read_based_effects.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_young/library_contrasts.R")
data <- read_gst("fc_counts.rds",young_tables)
d <- read_gst("fc_libraries.tsv",young_tables)
d$group <- d$grp
x <- data$adult
stopifnot(identical(colnames(x),d$lib))
peaks <- data$regions
sets <- with(peaks,list(lab_up=FDR<threshold & Fold>0,lab_down=FDR<threshold & Fold<0,lab_ns=FDR>.5))

# 1. Count assigned pairs at adult gains, losses and reference regions.
# Report the total-library effect of the reference regions as well.
counts <- lapply(sets,function(i) colSums(x[i,,drop=FALSE]))
values <- effects <- labels <- list()
for (name in names(sets)) {
  values[[name]] <- list(lib=log2(counts[[name]]/d$tot_aut),rel=log2(counts[[name]]/counts$lab_ns))
  scales <- if (name=="lab_ns") "lib" else c("lib","rel")
  for (scale in scales) {
    y <- values[[name]][[scale]]
    for (run in runs) {
      id <- paste(name,scale,run)
      i <- group_positions(d,run)
      fit <- welch_contrast(y,d,setNames(1,run))
      row <- data.frame(site_set=name,n_sites=sum(sets[[name]]),scale,run,
         n_ctrl=length(i$ctrl),n_mut=length(i$mut),effect=fit$estimate,lo=fit$lo,hi=fit$hi,welch_df=fit$df)
      if (min(lengths(i))>=2) {
        draws <- relabel(y,i)
        labels[[id]] <- data.frame(site_set=name,scale,run,draws)
        row$relabel_n <- nrow(draws)
        row$relabel_p <- mean(draws$in_tail)
      }
      effects[[id]] <- row
    }
  }
}
summary <- bind_rows(effects)
print(summary)
saveRDS(list(counts=counts,sets=sets,values=values),file.path(young_tables,"fc_shares.rds"))
write_precise(summary,file.path(young_tables,"fc_effects.tsv"))
write_precise(bind_rows(labels),file.path(young_tables,"fc_assignments.tsv.gz"))

# 2. The April adult contrast has no replicate variance. Compare
# pooling variances from the two 5-versus-5 assays with borrowing
# each age's variance separately. Both assume transferable variation.
within_group <- function(y,groups) {
  sample <- d$group %in% groups
  split <- split(y[sample],interaction(d$group[sample],d$genotype[sample],drop=TRUE))
  df <- sum(lengths(split)-1)
  residual <- sum(vapply(split,function(v) sum((v-mean(v))^2),0))
  list(variance=residual/df,df=df)
}
same_day <- list()
for (scale in c("lib","rel")) {
  y <- values$lab_up[[scale]]
  adult <- difference(y,group_positions(d,"a260404"))
  early <- difference(y,group_positions(d,"P12"))
  delta <- adult-early
  pool <- within_group(y,c("P13","a250917"))
  ad <- within_group(y,"a250917")
  p13 <- within_group(y,"P13")
  se <- c(sqrt(3*pool$variance),sqrt(2*ad$variance+p13$variance))
  df <- c(pool$df,se[2]^4/((2*ad$variance)^2/ad$df+p13$variance^2/p13$df))
  width <- qt(.975,df)*se
  same_day[[scale]] <- data.frame(scale,a260404=adult,P12=early,difference=delta,
    sd_model=c("pooled SD (P13 + a250917)","adult SD for 260404 side, P13 SD for P12 side"),
    se,df,lo=delta-width,hi=delta+width,sd_pooled=sqrt(pool$variance),
    sd_adult250917=sqrt(ad$variance),sd_P13=sqrt(p13$variance))
}
print(bind_rows(same_day))
write_precise(bind_rows(same_day),file.path(young_tables,"samerun_aggregate.tsv"))
cat("Saved aligned-end effects and borrowed-variance intervals in",young_tables,"\n")
