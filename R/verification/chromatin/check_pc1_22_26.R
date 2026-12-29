# verification/chromatin/check_pc1_22_26.R
# Require exact equality of all 33a and retained input values, then all
# 50 bp memberships, territory, map fields and regression objects.
# Previously printed quintile values used 15 decimal digits. Allow
# 5e-15 relative plus 1e-16 absolute at that earlier text boundary.
# Working directory: research/R
# Rscript verification/chromatin/check_pc1_22_26.R

source("verification/chromatin/compare_tables.R")
source("22_ubiquitin/paired_pc1.R")
fields <- c("chrom","start","end","adult_ctrl","P13_ctrl","clean","adult_change","P13_change","ntss")
x <- paired_compartments(fields)
y <- paired_compartments(fields,"retained")
compare_tables("pc1_22_26",x,y,c("chrom","start","end"))
territory <- "22_ubiquitin/tables"
maps <- "26_background/tables"
for (table in c("pc_quintiles.tsv.gz","pc_thresholds.tsv","territory_bins.tsv")) {
  a <- fread(file.path(territory,table))
  b <- fread(file.path(territory,"supplied_pc1",table))
  key <- intersect(c("chrom","start","end","age","index","cls","pcq","dist"),names(a))
  numeric <- intersect(c("adult_ctrl","P13_ctrl","boundary"),names(a))
  compare_tables(paste0("pc1_reconnected_",sub("[.]tsv.*","",table)),a,b,key,numeric,1e-16,5e-15)
}
matches <- rbindlist(lapply(paste0("chr",1:19,"_pc.rds"),function(f) {
  a <- readRDS(file.path(territory,"labels",f))
  b <- readRDS(file.path(territory,"supplied_pc1",f))
  if (!identical(a,b)) stop("Investigate compartment assignment ",f)
  data.table(file=f,fields=names(a),bins=lengths(a),mismatch=0L)
}))
fwrite(matches,"verification/chromatin/pc1_22_membership.tsv",sep="\t")
cat(sum(matches$bins),"50 bp compartment or distance labels exactly equal\n")
keys <- list(map_pc1=c("chrom","mb"),pc_means=c("chrom","mb"),pc_strata="q",map_density_residual="map_dates")
for (table in names(keys)) {
  f <- paste0(table,".tsv")
  compare_tables(paste0("pc1_reconnected_",table),file.path(maps,"maps",f),
        file.path(maps,"supplied_pc1",f),keys[[table]])
}
a <- readRDS(file.path(maps,"maps/density_fits.rds"))
b <- readRDS(file.path(maps,"supplied_pc1/density_fits.rds"))
stopifnot(identical(a,b))
cat("All six density model objects exact\n")
