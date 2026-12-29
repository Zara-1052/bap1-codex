# verification/chromatin/check_22qr.R
# Check membership and all decision flags exactly, four displayed
# date effects at their printed precision, signed means and profile
# estimates at 1e-11 for log2, ratios, and grouping order.
# Working directory: research/R
# Rscript verification/chromatin/check_22qr.R

source("verification/chromatin/compare_tables.R")
out <- "22_ubiquitin/tables"
audit <- file.path(out,"sensitivity/audit")
source <- "../reviews/opus_audit/code_delegates_1"
reference <- "../investigations/ub_composition"
docfix <- "../reviews/opus_audit/docfix"
plot <- file.path(out,"main_figure")
summary <- fread(file.path(audit,"restricted_distance.tsv"),na.strings="NA")
dates <- fread(file.path(audit,"restricted_dates.tsv"),na.strings="NA")
show_dates <- function(x) paste(ifelse(is.na(x),"+nan",sprintf("%+.3f",x)),collapse=";")
label <- dates[order(date),.(per_date=show_dates(log2_mut_ctrl)),by=.(cls,restriction,distance)]
keys <- c("cls","restriction","distance")
compare_tables("22_outcome_restrictions",merge(summary,label,by=keys),
         file.path(source,"results/c8_quiet_by_distance_diffbind_restriction.tsv"),
         keys,c("territory_mb","mean_over_dates"),1e-11,thresholds=list(mean_over_dates=0))
independent <- fread(file.path(audit,"independent_dates.tsv"),na.strings="NA")
d <- independent[order(date),.(territory_Mb=territory_Mb[1L],mean_over_dates=mean(effect,na.rm=TRUE),
                  per_date=show_dates(effect),n_dates_negative=sum(effect<0,na.rm=TRUE)),by=.(restriction,distance)]
compare_tables("22_distance_recount",d,file.path(source,"verify/results/v4_distance_gradient.tsv"),
               c("restriction","distance"),c("territory_Mb","mean_over_dates"),1e-11,thresholds=list(mean_over_dates=0))
summary <- fread(file.path(audit,"sensitivity_dates.tsv"))
old <- fread(file.path(source,"results/c14_sensitivity_reproduce.tsv"))
compare_tables("22_sensitivity_review",summary[,.(mean_over_dates=mean(effect)),by=quantity],
               old[,!"per_date"],"quantity","mean_over_dates",1e-11,thresholds=list(mean_over_dates=0))
printed <- old[,.(effect=as.numeric(strsplit(gsub("\\[|\\]","",per_date),", ",fixed=TRUE)[[1L]])),by=quantity]
printed[,position:=seq_len(.N),by=quantity]
study <- summary[order(date),.(effect=round(effect,3L),position=seq_len(.N)),by=quantity]
compare_tables("22_sensitivity_dates",study,printed,c("quantity","position"))

# Independently read each original panel input. Only one panel changed
# its numerical source in the closing revision. Preserve both versions.
fresh <- function(name) fread(file.path(plot,paste0(name,".tsv")))
sourceA <- fread(file.path(reference,"results/lab_scale_effects.tsv"))
classes <- c("active","ub_other","flank","quiet_inter","quiet_genic","me3_only")
a <- melt(sourceA[class %in% classes],id.vars=c("class","date"),
            measure.vars=c("share_scale","lab_scale"),variable.name="scale",variable.factor=FALSE)
a[,y:=7L-match(class,classes)+ifelse(scale=="share_scale",.15,-.15)]
compare_tables("22_plot_A",fresh("scale_points"),a,c("date","class","scale"),c("value","y"),1e-11)
compare_tables("22_plot_A_mean",fresh("scale_means"),a[,.(value=mean(value),dates=.N),by=.(scale,class,y)],
               c("class","scale"),c("value","y"),1e-11)
sourceB <- fread(file.path(reference,"sensitivity/results/distance_date_effects.tsv"))
bins <- c("0-0.5kb","0.5-1kb","1-2kb","2-5kb","5-10kb","10-20kb","20-50kb","50-100kb","100-200kb","200-500kb",">500kb")
b <- sourceB[exclusion=="excl_ctrl_me3_and_diffbind_ub" & gene_set %in% c("intergenic","genic") &
              distance %in% bins]
b[,position:=match(distance,bins)]
compare_tables("22_plot_B",fresh("distance_points"),b,c("date","gene_set","distance"),"log2_mut_ctrl",1e-11)
compare_tables("22_plot_B_mean",fresh("distance_means"),b[,.(effect=mean(log2_mut_ctrl),dates=.N),
                by=.(gene_set,distance,position)],c("gene_set","distance"),"effect",1e-11)
q <- fread(file.path(reference,"results/date_effects.tsv"))[mark=="H2AK119ubLate"]
direct <- melt(q,id.vars=c("date","me3_only"),measure.vars=c("quiet","quiet_inter","quiet_genic"))
direct[,y:=8L-as.integer(variable)]
direct[,value:=me3_only-value]
compare_tables("22_plot_C_dates",fresh("domain_dates")[,!"label"],direct[,.(date,y,value)],c("date","y"),"value",1e-11)
compare_tables("22_plot_C_means",fresh("domain_means")[,!"label"],direct[,.(value=mean(value)),by=y],"y","value",1e-11)
c <- fread(file.path(reference,"compartment/matched_contrasts.tsv"))[mark=="ub" & age=="adult" &
                 focal=="me3_only" & pc %in% c("A(q3-4)","B(q0-1)")]
c <- c[,.(y=ifelse(pc=="A(q3-4)",4L,3L),left=min,value=mean,right=max)]
compare_tables("22_plot_C_pc1",fresh("compartments")[,!"label"],c,"y",c("left","value","right"),1e-11)
h <- fread(file.path(reference,"lab_trace/results/heldout_density_summary.tsv"))[
    comparison=="me3_all vs quiet_strict5" & decile %in% 4:6]
v <- fread(file.path(source,"verify/results/v7_density_unit_summary.tsv"))[n_splits==6L & decile %in% 4:7]
density <- data.table(version=c("historical","reported"),
         left=c(min(h$diff_min),min(v$diff_mean)),
         value=c(mean(h$diff_mean),v[unit=="per_nonN_base" & quiet_subset=="heldout_mutpeaks" &
                                  decile %in% 4:6,mean(diff_mean)]),right=c(max(h$diff_max),max(v$diff_mean)))
compare_tables("22_plot_C_density",fresh("density_versions")[,!c("label","y")],density,
               "version",c("left","value","right"),1e-11)
esc <- fread(file.path(reference,"esc_control/results/contrasts.tsv"))[mark=="ub" & mode=="all" &
        mask=="esc" & contrast=="me3_only-quiet",.(pair,value=estimate)]
compare_tables("22_plot_C_esc",fresh("esc_pairs")[,.(pair,value)],esc,"pair","value",1e-11)
d <- melt(fread(file.path(reference,"results/figure_panelD.tsv")),id.vars="q",variable.name="mark",variable.factor=FALSE)
d[,decile:=q+1L]
compare_tables("22_plot_D",fresh("activity"),d,c("q","mark"),"value",1e-11)
# Verify the historical source revisions from the published diffs
# in temporary copies, with no fuzzy matching.
versions <- list()
for (panel in c("main","polycomb")) {
  filename <- paste0("figure_",panel,".py")
  old <- file.path(docfix,"before",filename)
  patch <- file.path(docfix,"diffs",paste0(filename,".diff"))
  new <- file.path(reference,"code",filename)
  path <- tempfile(pattern="figure_revision_",fileext=".py")
  stopifnot(file.copy(old,path),system2("patch",c("--fuzz=0","-s",path,patch))==0L)
  digest <- function(x) digest::digest(file=x,algo="sha256",serialize=FALSE)
  versions[[panel]] <- data.table(panel,before=digest(old),after=digest(path),current=digest(new))
}
evidence <- rbindlist(versions)
fwrite(evidence,"verification/chromatin/22_figure_releases.tsv",sep="\t")
stopifnot(all(evidence$after==evidence$current))
cat("All panel inputs, means, earlier density endpoints and revised source patches verified\n")
