# 25_assays/section_25v8_class_means.R
# How many pairs support a mean for an individual peak class and overlay?
# Unit: an assay, a primary class and one DiffBind overlay category.
# Inputs: 25g contrast and enrichment tables, plus the coordinate repeat
# in 92o. Outputs: tables/revisions/class_means/ including the original
# console groups and the changes under each preparation and start rule.
# Working directory: research/R
# Rscript 25_assays/section_25v8_class_means.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "25_assays/tables/revisions/class_means"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
files <- c(as_read="25_assays/tables/excess",workbook="92_provenance/tables/overlay/assays/excess")
means <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
groups <- c("closure_me3_only","active__up","active__invariant","active__none",
            "active__down","ub_other__up","ub_other__invariant","ub_other__down",
            "me3_only__down","me3_only__invariant","me3_only__none","me3_only__up",
            "bivalent__down","bivalent__none","quiet_inter__none","quiet_genic__none","flank__none")

# 25v8.1  Trace H2AK119ub gains at control active sites ----
# The same four P12 control and mutant pairs can provide a raw change
# and a different number of interpretable excess ratios. Inspect both
# the control enrichment and which pairs clear the 1.5-fold threshold.
adjusted <- rbindlist(lapply(files,function(path)
  fread(file.path(path,"cell_diagnostic_reported.tsv"))),idcol="start_rule")
adjusted[,primary:=assay!="RING1B_adult" | startsWith(pair,"260810")]
example <- adjusted[start_rule=="as_read" & assay=="H2AK119ub_P12" & quantity=="active__up"]
print(example[,.(pair,ctrl,mut,expected,e_ctrl,stable,raw,adj)])
stopifnot(!anyDuplicated(adjusted,by=c("start_rule","assay","pair","quantity")),
          all((adjusted$e_ctrl>=1.5)==adjusted$stable),!any(is.finite(adjusted$adj) & !adjusted$stable))

# 25v8.2  Calculate means with and without unsupported pairs ----
# These estimates use the original rounded territory fractions from
# 25g. The mean of finite adjusted effects is a more selected target
# than the raw average. Compare both on the supported pairs as well.
cell_means <- function(d) {
  d[,.(pairs=.N,raw_mean=means(raw),min_enrichment=min(e_ctrl),max_enrichment=max(e_ctrl),
       n_enriched=sum(stable),n_adjusted=sum(is.finite(adj)),adjusted_mean=means(adj),
       raw_supported=means(raw[is.finite(adj)])),by=.(start_rule,assay,quantity)]
}
cell <- rbindlist(list(all=cell_means(adjusted),primary=cell_means(adjusted[primary==TRUE])),
                  idcol="cohort")
print(cell[start_rule=="as_read" & cohort=="all" & n_adjusted<pairs,
           .(assay,quantity,pairs,n_adjusted,raw_mean,raw_supported,adjusted_mean)])
write_precise(cell,file.path(out,"adjusted.tsv"))

# 25v8.3  Keep the raw class means and their compositional baseline ----
# The original report used all four RING1B pairs. A change in the
# me3-only share rescales the remaining classes by a common factor.
# Closure is a separate number alongside the 16 raw overlap classes.
raw <- rbindlist(lapply(files,function(path)
  fread(file.path(path,"signal_fraction_pairs.tsv"))),idcol="start_rule")
closure <- unique(raw[,.(start_rule,assay,pair,primary,quantity="closure_me3_only",raw=closure_me3_only)])
visible <- raw[quantity %in% groups,.(start_rule,assay,pair,primary,quantity,raw)]
values <- rbind(visible,closure)
stopifnot(!anyDuplicated(values,by=c("start_rule","assay","pair","quantity")))
averages <- function(x) {
  x[,.(pairs=.N,available=sum(is.finite(raw)),value=means(raw)),by=.(start_rule,assay,quantity)]
}
observed <- rbindlist(list(all=averages(values),primary=averages(values[primary==TRUE])),idcol="cohort")
write_precise(values,file.path(out,"pair_values.tsv"))
write_precise(observed,file.path(out,"raw.tsv"))

# 25v8.4  Compare the same class before and after the BED correction ----
# A one-base change can alter an overlap and therefore an enrichment
# decision. Keep the number of contributing pairs in both versions.
changes <- dcast(cell,assay+cohort+quantity~start_rule,
                 value.var=c("n_adjusted","adjusted_mean","raw_mean"))
changes[,count_changed:=n_adjusted_as_read!=n_adjusted_workbook]
changes[,adjusted_change:=adjusted_mean_workbook-adjusted_mean_as_read]
changes[,raw_change:=raw_mean_workbook-raw_mean_as_read]
changes[,adjusted_sign_change:=sign(adjusted_mean_workbook)!=sign(adjusted_mean_as_read)]
print(changes[,.(comparisons=.N,counts=sum(count_changed),largest_raw=max(abs(raw_change)),
                 largest_adjusted=max(abs(adjusted_change),na.rm=TRUE),
                 sign_changes=sum(adjusted_sign_change,na.rm=TRUE)),by=cohort])
write_precise(changes,file.path(out,"coordinate_changes.tsv"))

# 25v8.5  Preserve the background, Hox and territory quantities printed
# alongside these groups. Distinguish averages of numbered pairs from
# averages of date-level changes, even where the groups overlap.
snr <- fread(file.path(files["as_read"],"snr_diagnostic.tsv"))[release=="reported"]
quantities <- c("R_quiet","R_me3_only","R_active","R_bivalent","R_ub_other","R_ov_up",
                "R_ov_down","adj_me3_only","adj_active","adj_bivalent","adj_ub_other","adj_ov_up","adj_ov_down")
stats <- snr[,lapply(.SD,means),by=.(assay,unit_type),.SDcols=quantities]
hox <- fread(file.path(files["as_read"],"hox_pair_effects.tsv"))
clusters <- hox[,.(log2_share_ratio=mean(log2_share_ratio),R_hox=mean(R_hox)),by=assay]
territory <- fread(file.path(files["as_read"],"cell_territory.tsv"))
territory[,percent:=100*territory_share]
write_precise(stats,file.path(out,"date_and_pair_means.tsv"))
write_precise(clusters,file.path(out,"hox.tsv"))
write_precise(territory,file.path(out,"readable_area.tsv"))
cat("Saved all reported assay means in",out,"\n")
