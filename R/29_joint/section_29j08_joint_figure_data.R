# 29_joint/section_29j08_joint_figure_data.R
# What signal shapes and individual library contrasts underlie the joint figure?
# Unit    a tertile cell, a mutant relative-signal threshold or one of four paired libraries
# Inputs  29j01 thresholds, 29j02 site table and 29j03 measured library contrasts
# Outputs 29_joint/tables/ eight-digit plotting data, both survival rules, heat maps, means and individual pairs
# From research/R in mariner_env run
# Rscript 29_joint/section_29j08_joint_figure_data.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("shared/decimal_input.R")
out <- joint_root
site_input <- fread(file.path(out,"joint_sites_all.tsv.gz"))
cutoff <- fread(file.path(out,"joint_references.tsv"))[group=="reference" & quantile==.1,threshold]

# 29j08.1  Restore the eight-digit site-table handoff used in the plots ----
# The averaging and classification in 29j01–03 use the measured values.
# Only the figure reads this rounded intermediate. Preserve exact IDs.
levels <- names(site_input)[vapply(site_input,is.double,TRUE)]
printed <- copy(site_input)
for (field in levels) set(printed,j=field,value=sprintf("%.8g",site_input[[field]]))
file <- file.path(out,"joint_sites_plotted.tsv.gz")
fwrite(printed,file,sep="\t",na="NA",quote=FALSE)
sites <- as.data.table(tsv_decimal(file))
cells <- sites[,.(n=.N,new=sum(relative_new),mean_log2=mean(me3_d),percent=100*mean(relative_new)),by=.(early,k36)]
setorder(cells,-early,k36)
print(cells)
write_precise(cells,file.path(out,"joint_heatmap.tsv"))

# 29j08.2  Keep the first and corrected empirical curves ----
# A step reports the fraction at or above a threshold. The first
# display counted tied values one at a time and stopped at the data
# range. The later display uses a unique grid and both axis limits.
corner <- list("High P12, low K36"=sites[early==3L & k36==1L,ref_mut],
               "Low P12, high K36"=sites[early==1L & k36==3L,ref_mut])
current <- initial <- checks <- list()
for (label in names(corner)) {
  values <- sort(corner[[label]])
  n <- length(values)
  initial[[label]] <- data.table(level=values,fraction=rev(seq_len(n))/n)
  grid <- sort(unique(c(.004,values[values>.004 & values<2.6],2.6)))
  current[[label]] <- data.table(level=grid,fraction=(n-findInterval(grid,values,left.open=TRUE))/n)
  checks[[label]] <- data.table(n,tied=n-uniqueN(values),below_min=sum(values<=.004),above_max=sum(values>=2.6),
                        at_reference=sum(values>=cutoff),reference_tenth=cutoff)
}
old <- rbindlist(initial,idcol="group")
curve <- rbindlist(current,idcol="group")
membership <- rbindlist(checks,idcol="group")
print(membership)
write_precise(old,file.path(out,"initial_survival.tsv"))
write_precise(curve,file.path(out,"survival_plot.tsv"))
write_precise(membership,file.path(out,"survival_denominators.tsv"))

# 29j08.3  Display every paired difference with its mean and t interval ----
# The upper and lower site groups use location-adjusted weights.
# A positive value means that the high-P12, low-K36 group gains
# relatively more adult H3K27me3 signal than the opposite corner.
estimates <- pairs <- list()
ctrl <- primary_tracks("me3","ctrl")
mut <- primary_tracks("me3","mut")
for (scope in c("training","holdout","all")) {
  input <- readRDS(file.path(out,paste0("matched_",scope,".rds")))
  selected <- input$samples[test=="combined" & mode=="loc" & window=="local"]
  point <- input$ratio[test=="combined" & mode=="loc" & window=="local"]
  difference <- selected$log2contrast[match(mut,selected$track)]-selected$log2contrast[match(ctrl,selected$track)]
  stopifnot(abs(mean(difference)-point$ratioD)<1e-12)
  pairs[[scope]] <- data.table(track_pair=1:4,ratioD=difference)
  estimates[[scope]] <- point[,.(ratioD,ratio_low,ratio_high)]
}
data <- rbindlist(pairs,idcol="group")
summary <- rbindlist(estimates,idcol="group")
print(summary)
write_precise(data,file.path(out,"paired_plot.tsv"))
write_precise(summary,file.path(out,"paired_summary.tsv"))
cat("Saved the heat maps, two empirical curves and paired effects in",out,"\n")
