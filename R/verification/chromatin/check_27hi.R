# verification/chromatin/check_27hi.R
# Exact fields for coordinates, counts, levels of support and signs.
# Rank correlations, means, quantiles, log fold changes and scale factors
# allow a 1e-12 absolute plus 1e-12 relative discrepancy for arithmetic.
# Working directory: research/R
# Rscript verification/chromatin/check_27hi.R
source("verification/chromatin/compare_tables.R")
ref <- "../investigations/polycomb/results"
base <- "27_esc/tables"
check <- function(folder,name,keys,values=character(),thresholds=list()) {
  path <- paste0("conway_",name,".tsv",if(name=="ev_50kb_counts") ".gz" else "")
  compare_tables(paste0("27_",name),file.path(base,folder,path),file.path(ref,path),
                 keys,values,1e-12,1e-12,thresholds)
}
check("reference","pilot_position",c("run","subset"))
check("reference","pilot_comparison",c("run","group"),c("mean_hard","mean_full","rho","hard_normalizer","full_normalizer"))
check("reference","pilot_called_sites",c("chrom","start","end"),"fraction")
extent <- fread(file.path(base,"reference/inside_peaks.tsv"))
log <- readLines("../investigations/polycomb/logs/conway_peak_visibility.log")
rows <- grep("^(hard|full) (all|distinct) retained ",log,value=TRUE)
test <- fread(text=paste(rows,collapse="\n"),header=FALSE)
compare_tables("27_usable_peaks",extent,test[,.(ref=V1,mode=V2,retained=V4,in_peaks=V9,
                analytical_50kb=V13,active_50kb=V17)],c("ref","mode"))
check("calibration","ev_50kb_counts",c("row","chrom","start","end"))
check("calibration","ev_50kb_validation",c("gsm","run"),"fraction")
check("calibration","ev_scales","gsm",c("rx","control_ratio","cpm_factor","rx_factor","dm_factor"))
pairs <- c("contrast","mark","rep","first","second")
check("calibration","ev_levels",c(pairs,"pop","scale"),
      c("first_mean","second_mean","ratio","median","mean_log","q10","q90"),
      list(ratio=0,median=0,mean_log=0))
check("calibration","ev_density",c(pairs,"pop"),
      c("rho","mean_first","mean_second","median_first","median_second"))
check("calibration","ev_spike",pairs,c("first_rx","second_rx","log2_rx","fly_change","input_change"),
      list(log2_rx=0,fly_change=0,input_change=0))
check("calibration","ev_agreement",c("type","subject","mark","pop"),"rho",list(rho=0))
