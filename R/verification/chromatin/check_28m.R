# verification/chromatin/check_28m.R
# Original display inputs for A–B use four printed decimals. Require
# exact agreement there and for all category and split positions.
# Elsewhere use 1e-11 for reductions of log2 estimates and 1e-12 for
# map correlations as in 28e and 26. Verify plotted value signs.
# Working directory: research/R
# Rscript verification/chromatin/check_28m.R

source("verification/chromatin/compare_tables.R")
out <- "28_specificity/tables/plots"
root <- "../investigations/ub_composition/specific/results"
source_data <- function(name) fread(file.path(root,name),na.strings=c("","NA"))
read <- function(name) fread(file.path(out,"historical",name),na.strings=c("","NA"))
tail <- source_data("summary/tails_summary.tsv")[universe=="me3" & subset=="me3_all" &
          tmin==10 & rank=="raw" & ref %in% c("q01","local250")]
ab <- read("AB_tails.tsv")
expected <- rbindlist(lapply(c("loss","gain"),function(choice) {
  d <- tail[direction==choice][order(ref,tail)]
  x <- rep(0:2,2L)
  key <- d[,.(ref,direction,tail)]
  rbind(cbind(key,x=x-.12,series="domain",held=d$held,low=d$held_min,high=d$held_max),
        cbind(key,x=x+.12,series="quiet",held=d$quiet_held,low=NA_real_,high=NA_real_),
        cbind(key,x=x,series="noise",held=d$binom_held,low=NA_real_,high=NA_real_))
}))
compare_tables("28_plot_AB",ab,expected,c("ref","direction","tail","series"),"x",1e-15)
hox <- source_data("hox_by_date.tsv")[region=="me3_peak_bins"][order(cluster,date)]
reference <- c("q01","local1000","local250")
c <- rbindlist(lapply(1:3,function(j) {
  x <- rep(0:3,each=4L)+(j-2)*.25+rep(c(-.06,-.02,.02,.06),4L)
  data.table(cluster=hox$cluster,date=hox$date,ref=reference[j],value=hox[[paste0("excess_",reference[j])]],x)
}))
compare_tables("28_plot_C",read("C_hox.tsv"),c,c("cluster","date","ref"),c("x","value"),1e-11,thresholds=list(value=0))
d <- rbindlist(lapply(c("q01","local250"),function(id) {
  q <- source_data(paste0("density_strata_ubpeak_check_",id,"_summary.tsv"))
  q[set %in% c("peaks","primary_no_ub_peak","samewidth_no_ub_peak") & n>=20,.(ref=id,set,decile,n,held,held_min,held_max,x=decile+1L)]
}))
compare_tables("28_plot_DE",read("DE_density.tsv")[,!c("supported_splits","readable_bp_version")],d,c("ref","set","decile"),
               c("n","held","held_min","held_max"),1e-11,thresholds=list(held=0))
by <- source_data("regional_maps_1mb_by_date.tsv.gz")[mark=="H2AK119ubLate" & quiet_bp>=200000L]
by[,date:=as.character(date)]
window <- dcast(by,chrom+mb~date,value.var="lr")
window[,first:=(get("2023-09-27")+get("2024-01-03"))/2]
window[,last:=(get("2024-07-25")+get("2025-05-14"))/2]
window[,visible:=pmax(abs(first),abs(last))<=1.6]
compare_tables("28_plot_F",file.path(out,"F_split.tsv"),window,c("chrom","mb"),
            c(sort(unique(by$date)),"first","last"),1e-11,thresholds=list(first=0,last=0))
joint <- source_data("regional_maps_1mb_mean.tsv.gz")[complete.cases(H2AK119ubLate,H3K27me1Late,H3K27acLate)]
compare_tables("28_plot_F_shared",file.path(out,"F_shared.tsv"),joint,c("chrom","mb"),names(joint)[3:6],1e-11)
stats <- data.table(pair=c("date halves","H3K27me1","H3K27ac"),
        n=c(nrow(window),nrow(joint),nrow(joint)),r=c(cor(window$first,window$last),
        cor(joint$H2AK119ubLate,joint$H3K27me1Late),cor(joint$H2AK119ubLate,joint$H3K27acLate)))
compare_tables("28_plot_F_correlations",file.path(out,"F_correlations.tsv"),stats,"pair","r",1e-12)
for (v in c("historical","fixed","mask_only","corrected")) {
  address <- file.path(out,v)
  x <- fread(file.path(address,"AB_tails.tsv"),na.strings="NA")
  y <- fread(file.path(address,"DE_density.tsv"))
  z <- fread(file.path(address,"C_hox.tsv"))
  stopifnot(nrow(x)==36L,nrow(z)==48L,all(y$n>=20L),all(y$supported_splits %in% 1:6),
    all(x[series=="domain",held>=low & held<=high]),all(y$held>=y$held_min & y$held<=y$held_max))
  cat(v,nrow(x),"tail marks,",nrow(y),"density means,",nrow(z),"Hox points\n")
}
