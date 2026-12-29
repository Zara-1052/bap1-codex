# Rscript verification/chromatin/check_23runs.R from research/R.
# Five significant digits are available for all original floating fields,
# including totals printed in scientific notation. Use half a last place
# in relative terms, plus 2e-7 absolute for GLM uncertainty or near-zero
# differences. The independent L-BFGS-B check stops on relative decrease
# and may leave small final gradients. Require its effects within 5e-5
# absolute in log2 units and report attained gaps separately.
source("verification/chromatin/compare_tables.R")
out <- "23_active_domains/tables/runs"
ref <- "../reviews/opus_audit/me3_matching/verify/results"
v <- fread(file.path(ref,"v_libraries.tsv"))
compare_tables("23f_runs",file.path(out,"libraries.tsv"),v[,!"path"],"library")
groups <- list(raw="pair",strat=c("pair","comparator","spec"),glm=c("pair","model","term"),
               classes=c("pair","cls","overlay"),converse=c("pair","group","spec"),
               extra=c("pair","check"),crosscheck=c("part","pair","contrast","spec"))
for (label in names(groups)) {
  key <- groups[[label]]
  file <- paste0("v_",label,".tsv")
  x <- fread(file.path(out,"historical",file),na.strings=c("NA",""),integer64="double")
  y <- fread(file.path(ref,file),na.strings=c("NA",""),integer64="double")
  names <- setdiff(names(x),c(key,"date","ctrl","mut","n_t","n_c","n_strata","n_units","n_up","n_none"))
  if (label=="crosscheck") {
    diagnostic <- merge(x,y,by=key,suffixes=c("_R","_previous"))
    diagnostic[,delta:=adj_R-adj_previous]
    fwrite(diagnostic,"verification/chromatin/23h_solver.tsv",sep="\t")
    keep <- c(key,"raw","adj","kept","ub_chg_comp")
    compare_tables("23h_crosscheck",x[,..keep],y[,..keep],key,setdiff(keep,key),5e-5,5e-5,
                   thresholds=list(adj=0))
  } else {
    threshold <- if ("excess" %in% names) list(excess=0) else if ("coef_log2" %in% names) list(coef_log2=0) else list()
    compare_tables(paste0("23g_",label),x,y,key,names,2e-7,5e-5,thresholds=threshold)
  }
}
