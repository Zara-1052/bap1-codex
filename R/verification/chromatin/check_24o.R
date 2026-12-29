# Rscript verification/chromatin/check_24o.R
# The new teaching figure uses three previously verified numerical
# contrasts. Verify all shown points directly at the same absolute bounds.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables/comparison"
v <- "../reviews/opus_audit/code_delegates_1/verify/results"
offset <- fread(file.path(v,"v5_offset_prediction.tsv"))[date!="mean"]
old <- melt(offset,id.vars="date",measure.vars=c("observed","pred_share","pred_per_fragment"),
            variable.name="estimate",value.name="change")
old[,estimate:=factor(estimate,levels=levels(estimate),labels=c("Observed","Coverage share","Per fragment"))]
compare_tables("24o_offsets",fread(file.path(out,"offsets.tsv"))[,.(date=as.character(date),estimate,change)],
               old[,estimate:=as.character(estimate)],c("date","estimate"),"change",1e-11)
region <- fread(file.path(v,"v10_closure.tsv"))[set=="me3late",.(date,depth_q30u=ros_perfrag,share_q30u=ros_share)]
compare_tables("24o_regions",fread(file.path(out,"regions.tsv"))[,!c("collection")],region,"date",
               c("depth_q30u","share_q30u"),1e-11,thresholds=list(depth_q30u=0,share_q30u=0))
est <- fread(file.path(v,"v7_density_unit_summary.tsv"))[unit=="per_nonN_base" & n_splits==6L,
               .(quiet_subset,decile,diff=diff_mean,diff_min,diff_max)]
d <- fread(file.path(out,"supported_deciles.tsv"))
d[,quiet_subset:=sub("me3_all vs quiet_","",comparison)]
compare_tables("24o_contrast",d[,.(quiet_subset,decile,diff,diff_min,diff_max)],est,c("quiet_subset","decile"),
               c("diff","diff_min","diff_max"),1e-11,thresholds=list(diff=0))
