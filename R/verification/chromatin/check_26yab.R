# verification/chromatin/check_26yab.R
# Require exact counts, group membership, masks, eligibility and
# limiting class. Allow 1e-11 absolute + 1e-12 relative for ratios
# and regional comparisons. The sums of millions of float32 runs
# are accumulated separately per chromosome here, so use 1e-10
# relative on the final class totals only.
# Working directory: research/R
# Rscript verification/chromatin/check_26yab.R

source("verification/chromatin/compare_tables.R")
base <- "26_igg/tables"
ref <- "../reviews/opus_audit/igg_new"
inputs <- function(sub,name) fread(file.path(base,sub,paste0(name,".tsv")),na.strings=c("NA",""))
original <- function(name,secondary=FALSE) {
  folder <- if(secondary)"verify/results" else "results"
  fread(file.path(ref,folder,paste0(name,".tsv")),na.strings=c("NA",""))
}
shapes <- inputs("classes","class_shares")
archived <- original("class_shares")
key <- c("variant","track","cls")
compare_tables("26y_class_areas",shapes[,.(variant,track,cls,signal)],archived[,.(variant,track,cls,signal)],
               key,"signal",0,1e-10)
compare_tables("26y_class_fractions",shapes[,!"signal"],archived[,!"signal"],key,
        c("share","territory","enrichment"),1e-11,1e-12,thresholds=list(enrichment=1))
for (name in c("class_compare","b_bounds","background_reference","background_grid","o5_reproduction")) {
  x <- inputs("classes",name)
  y <- original(name)
  if(name=="background_grid") x <- x[eligible==TRUE,!c("eligible","nc","nm")]
  if(name=="o5_reproduction") setnames(y,1L,"cls")
  keys <- intersect(c("variant","track","cls","source","shape","b_ctrl","b_mut"),names(y))
  numeric <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],keys)
  compare_tables(paste0("26z_",name),x,y,keys,numeric,1e-11,1e-12,
     thresholds=list(change_per_background=0,log2_mut_over_ctrl=0))
}
for (name in c("class_variants","ub_fragment_shares_masks","b_bounds_verify")) {
  x <- inputs("masks",name)
  y <- original(name,TRUE)
  keys <- intersect(c("lib","geno","track","mask","cap","shape"),names(y))
  numeric <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(keys,"n","capval"))
  compare_tables(paste0("26aa_",name),x,y,keys,numeric,1e-12)
}
counts <- inputs("masks","masks")
stopifnot(counts[blacklisted==TRUE,sum(readable)]==12308L,
          counts[cre_region==TRUE,sum(readable)]==149061L,
          counts[cre_region | blacklisted,sum(bins)]==288899L)
s <- inputs("masks","blacklist_share")[order(track)]
stopifnot(all(round(s$black_fraction,4)==c(.0765,.0768)),all(round(s$black_intergenic_fraction,4)==c(.0587,.0590)))
mb <- "mb_table.tsv.gz"
x <- fread(file.path(base,"spatial",mb))
y <- fread(file.path(ref,"results",mb))
fields <- setdiff(names(x),c("chrom","mb","quiet_bp","readable_bp",grep("IgG",names(x),value=TRUE)))
compare_tables("26ab_mb_table",x,y,c("chrom","mb"),fields,1e-11,1e-12)
name <- "correlations_10kb_1mb"
compare_tables("26ab_spatial",inputs("spatial",name),original(name),c("scale","a","b"),
             c("spearman","pearson_log1p_capped"),1e-11,1e-12,
             thresholds=list(spearman=0,pearson_log1p_capped=0))
cat("Matched masks, capped and uncapped fractions and the original two spatial scales.\n")
