# Rscript verification/contacts/check_92e5.R
source("verification/contacts/compare.R")
folder <- "92_provenance/tables/compartment"
root <- "../reviews/opus_audit/upstream"
read <- function(name) fread(file.path(folder,paste0(name,".tsv")))
checks <- list()
checks$parity <- check_columns(read("parity_maxima")[,.(mark,opus_vs_forward=round(opus_vs_forward,4),
                         forward_vs_full=round(forward_vs_full,4))],
       data.table(mark=c("ac_P12","me3_P12","ring1b","ub_P12"),opus_vs_forward=c(.0016,.002,.001,.0005),
                forward_vs_full=c(.0029,.008,.0123,.0024)),"reported parity bounds",keys="mark")
logs <- readLines(file.path(root,"logs/small_summaries.log"))
areas <- fread(text=paste(grep("^cre_",logs,value=TRUE),collapse="\n"),header=FALSE,col.names=c("measure","Mb"))
# pandas/NumPy rounds the scaled number before dividing by 10^4.
# The Atoh1 unreadable area is exactly 1550 bp, or 15.5 units here.
checks$cre <- check_columns(read("cre_areas")[,Mb:=round(Mb*1e4)/1e4],areas,"nonempty territories",keys="measure")
shares <- fread(text=paste(grep("^2[0-9]+_pair",logs,value=TRUE),collapse="\n"),header=FALSE,
                 col.names=c("unit","ctrl","mut"))
checks$fractions <- check_columns(read("complexity_pairs")[,.(unit,ctrl=round(ctrl,3),mut=round(mut,3))],
                           shares,"library retention fractions",keys="unit")
checks$cor <- check_columns(read("ring_correlations")[,.(version,me3=round(gap_r_me3,3),active=round(gap_r_active,3))],
                 data.table(version=c("full_dedup","full_nodedup","half_dedup"),me3=c(-1,NA,-.999),
                          active=c(-.963,NA,-.970)),"complexity correlations",keys="version")
# The original README states only a rounded intercept near -0.60.
# Independently recover the full regression coefficients by centering.
e <- fread(file.path(root,"results/ring1b_dedup_unit_effects.tsv"))[version=="full_dedup"]
expected <- rbindlist(lapply(c("me3_only","active"),function(k) {
   y <- e[[paste0(k,"_minus_quiet")]]
   x <- e$log2_unique_frac_mut_over_ctrl
   b <- sum((x-mean(x))*(y-mean(y)))/sum((x-mean(x))^2)
   data.table(contrast=k,n=length(y),intercept=mean(y)-b*mean(x),slope=b,r=cor(x,y),df=length(y)-2L)
}))
checks$model <- check_columns(read("complexity_fits"),expected,"unadjusted complexity regression",
                          keys="contrast",tolerance=1e-12,exact=c("df","n"))
write_comparisons(checks,"92e5.tsv")
