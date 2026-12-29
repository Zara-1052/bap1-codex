# Rscript verification/chromatin/check_anchors.R from research/R
# Match every field used in either 20d or 21b, before excluding a single
# locus. Source order is essential even for centers shared across panels.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("20_fragments/site_inputs.R")
fields <- list(frank=c("chrom","center","clean","distal","ac_class","dhs_class"),
               lineage=c("chrom","center","primary","ref_type","separate_frank","no_frank_peak"),
               atac=c("chrom","center","selected","direction","clean","clean_2k"),
               ub=c("chrom","center","clean","clean_2k","direction"))
for (name in names(fields)) {
  x <- as.data.table(anchor_table(name,fields[[name]],"rebuilt"))
  y <- as.data.table(anchor_table(name,fields[[name]],"retained"))
  x[,site:=.I-1L]
  y[,site:=.I-1L]
  compare_tables(paste0("20_21_anchors_",name),x,y,"site")
}
# Recreate the full 21b center request from the regenerated inputs.
lineage <- as.data.table(anchor_table("lineage",fields$lineage,"rebuilt"))
lineage[,index:=.I-1L]
centers <- lineage[primary==TRUE,.(chrom,center,reference="lineage",index,group=as.character(ref_type))]
for (mark in c("atac","ub")) {
  x <- as.data.table(anchor_table(mark,fields[[mark]],"rebuilt"))
  x[,index:=.I-1L]
  centers <- rbind(centers,x[clean & clean_2k,.(chrom,center,reference=mark,index,group=as.character(direction))])
}
centers[,id:=.I-1L]
fwrite(centers,"verification/chromatin/21b_rebuilt_centers.tsv.gz",sep="\t",na="NA")
compare_tables("21b_connected",centers,"../investigations/asymmetry/results/centers.tsv.gz","id")
