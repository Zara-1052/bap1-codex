source("verification/chromatin/compare_tables.R")
out <- "28_redteam/tables"
source_dir <- "../reviews/opus_redteam"
reference <- file.path(source_dir,"results")
read_result <- function(folder,name) fread(file.path(folder,name),sep="\t",na.strings=c("NA",""),integer64="double")
fresh <- function(name) read_result(out,name)
archived <- function(name) read_result(reference,name)
# Integer counts, group memberships, all signs and rounded lengths are
# exact. For the unrounded ratios and fitted lines allow 1e-13 absolute
# and 2e-14 relative for binary64 log, summation and linear-fit ordering.
inputs <- "67_snp_blocks/redteam/counts"
counts <- fresh("lengths_by_base.tsv.gz")
audit <- fresh("length_audit.tsv")
quality <- read_result(inputs,"quality_keys.tsv")
key <- c("srr","chrom","high","at_250")
compare_tables("28r04a_quality",audit[,..key],quality[,..key],key[1:2])
hist <- rbindlist(lapply(unique(counts$srr),function(s) read_result(inputs,paste0("hist_",s,".tsv"))))
histogram <- counts[,.(n=sum(n)),by=.(srr,len_bin10=pmin(500L,span%/%10L*10L))]
compare_tables("28r04a_lengths",histogram,hist[n>0L],c("srr","len_bin10"))
stopifnot(sum(counts$n)==sum(hist$n),all(audit$move_to_long>0L))
print(audit[,.(fragments=sum(high),moved=sum(move_to_long))])
changes <- fresh("length_discrepancies.tsv")
stopifnot(all(changes$sub_hist==changes$sub_exact))
print(changes[,.(min_moved=min(moved_fraction),max_moved=max(moved_fraction),
                  min_error=min(median_error_bp),max_error=max(median_error_bp))])
compare_claim <- function(stem,by,discrete=character(),extension=".tsv") {
  name <- paste0("claim2_",stem,extension)
  x <- fresh(name)
  y <- archived(name)
  continuous <- setdiff(names(x)[vapply(x,is.numeric,TRUE)],
                         c(by,discrete,"n","start","end","width","p63_counts","acq"))
  compare_tables(paste0("28r_",stem),x,y,by,continuous,atol=1e-13,rtol=2e-14,
                 thresholds=setNames(rep(list(0),length(continuous)),continuous))
}
compare_claim("fragment_length_by_library","srr",c("sub","mono","di","median_len"))
fields <- "verification/chromatin/fields"
reference_groups <- read_result(fields,"28r05_assignments.tsv.gz")
g <- fresh("element_groups.tsv.gz")
stopifnot(identical(g$id,reference_groups$id))
compare_tables("28r05_groups",g[,names(reference_groups),with=FALSE],reference_groups,"id",
               c("ctrl_adult_ac_cpm","ac_density"),atol=1e-13,rtol=2e-14)
compare_tables("28r06_groups",fresh("ub_selections.tsv.gz"),read_result(fields,"28r06_assignments.tsv.gz"),
               c("id","split"),"initial_share_per_kb",atol=0,rtol=2e-14)
compare_claim("decile_effects",c("table","decile"))
compare_claim("width_density",c("width_tertile","ac_density_quintile"))
compare_claim("ub_level_by_ac",c("split","ctrl_ub_tertile","ac_density_quintile"))
compare_claim("library_pairs",c("date","mut","ctrl"))
fit <- fresh("pair_gradients.tsv")[fractions=="displayed",!"fractions"]
compare_tables("28r07_regression",fit,read_result(fields,"28r07_regressions.tsv"),"measure",
               c("r","intercept","slope"),atol=1e-13,rtol=2e-14)
increments <- fresh("date_increments.tsv")
stopifnot(sum(increments$change>0,na.rm=TRUE)==36L)
compare_claim("elements","id",extension=".tsv.gz")
compare_claim("celltype",c("celltype","ac_density_quintile"))
compare_claim("elements_access","id",extension=".tsv.gz")
compare_claim("granule_access",c("group","ac_density_quintile"))
compare_claim("element_granule_share","id",extension=".tsv.gz")
compare_claim("granule_share",c("granule_share","ac_density_quintile"))
printed <- readLines(file.path(reference,"claim2_log.txt"))
means <- fresh("marker_means.tsv")
stopifnot(all(sprintf("%s: mean ub over quintiles %+.3f, ac %+.3f, me1 %+.3f",
            means$celltype,means$ub,means$ac,means$me1) %in% printed))
# Check the corrected labels still describe the historical population.
fixed <- fresh("granule_corrected_labels.tsv")
correct <- fresh("claim2_granule_share.tsv")
fixed[,granule_share:=c("<0.5","0.5-0.7","0.7-0.85",">=0.85")[
    match(granule_share,c("[0,0.5]","(0.5,0.7]","(0.7,0.85]","(0.85,1]"))]]
compare_tables("28r10_labels",fixed,correct,c("granule_share","ac_density_quintile"))
print(fresh("share_boundary.tsv"))
print(fresh("granule_boundary_changes.tsv")[,.(n_changed=sum(change!=0),max_delta=max(abs(change)),
     sign_changes=sum(sign(ub_body_left)!=sign(ub_body_historical)))])
