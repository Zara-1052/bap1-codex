# From research/R in cleave   Rscript verification/rna/check_65pplot_versions.R
source("shared/precision.R")
required <- c("ggplot2","ggrepel","patchwork","pheatmap","tidyr","dplyr","data.table","scales")
versions <- data.frame(environment="cleave",package=c("R",required),
   version=c(as.character(getRversion()),vapply(required,function(k) as.character(packageVersion(k)),"")))
print(versions)
write_precise(versions,file.path(Sys.getenv("METH5_PROOF","verification/rna"),"65p_plot_versions.tsv"))
