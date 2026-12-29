# Rscript verification/chromatin/check_22p.R from research/R.
# Compare every rendered per-date value to its version in the independent
# archive, then verify the mean used by each line and large point.
source("verification/chromatin/compare_tables.R")
out <- "22_ubiquitin/tables/sensitivity"
ref <- "../investigations/ub_composition/sensitivity/results"
for (name in c("distance","filters","matched_distance","expression")) {
  x <- fread(file.path(out,paste0("plot_",name,".tsv")))
  sources <- switch(name,distance="distance",filters=c("filters","flank","fullmm10"),
                    matched_distance="matched",expression=c("expression","matched"))
  y <- rbindlist(lapply(sources,function(file)
    fread(file.path(ref,paste0(file,"_date_effects.tsv")),na.strings=c("NA",""))))
  if (name=="distance") y[,distance:=ifelse(distance=="in_peak","Peak",sub("kb$","",gsub("-","–",distance)))]
  if (name=="expression") y[setting=="expression_std_dac_tierN",group:=sub("_std$","",group)]
  if (name=="matched_distance") x[,distance:=NULL]
  fields <- if (name=="distance") c("gene_set","exclusion","distance") else c("setting","group")
  key <- c("date",fields)
  n <- c(distance=192L,filters=38L,matched_distance=56L,expression=44L)
  stopifnot(nrow(x)==n[[name]])
  z <- y[x[,..key],on=key,nomatch=0L]
  z[,mean_effect:=mean(log2_mut_ctrl),by=fields]
  cols <- c(key,"log2_mut_ctrl","mean_effect")
  compare_tables(paste0("22p_",name),x[,..cols],z[,..cols],key,c("log2_mut_ctrl","mean_effect"),2e-11)
}
# Summit profiles show the preparation mean within genotype, not a
# paired-date model coefficient. Rebuild these means independently.
profile <- fread("../investigations/temporal_order/results/summit_profiles.tsv.gz")
means <- profile[,.(mean_profile=mean(per_M_readable)),by=.(mark,genotype,len,pos)]
compare_tables("22i_curves","22_ubiquitin/tables/temporal/summit_plot.tsv",means,c("mark","genotype","len","pos"),
               "mean_profile",2e-11)
