# 26_background/section_26e_igg_shape.R
# Can the spatial distribution of the earlier IgG control account for the shifts?
# Unit: a class in the mean library, a paired class or one quiet megabase.
# Inputs: 25g observed class shares, 26b IgG signal and 26c quiet maps.
# Outputs: tables/igg/ class comparisons, admissible background grid,
# regional correlations and alternate quiet-based estimates in all assays.
# Working directory: research/R
# Rscript 26_background/section_26e_igg_shape.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("25_assays/excess_share.R")
folder <- peak_result_dir("26_background","tables")
out <- file.path(folder,"igg")
cells <- fread(file.path(out,"cell_signal.tsv"))
hox <- fread(file.path(out,"hox_signal.tsv"))
windows <- fread(file.path(out,"quiet_windows.tsv.gz"))
maps <- fread("26_background/tables/maps/regional_maps_1mb_mean.tsv.gz")
profiles <- readRDS(if (workbook_start) file.path(overlay_root,"assays/excess/shares_and_territory.rds") else
                      "25_assays/tables/excess/shares_and_territory.rds")
x <- profiles$x
t <- profiles$t
core <- class_names[1:7]
ub <- x[assay=="H2AK119ub_adult_reference"]
stopifnot(nrow(ub)==12L)

# 26e.1  Measure the empirical background shape ----
# This control is integrated signal. The target antibody uses counts of
# unique fragment midpoints. Agreement or disagreement is descriptive.
igg_profile <- function(gt) {
  z <- cells[genotype==gt]
  usable <- z[class!="unreadable"]
  g <- usable[,setNames(share,paste(class,overlay,sep="__"))]
  for (cls in core) g[cls] <- usable[class==cls,sum(share)]
  g["quiet"] <- sum(g[c("quiet_inter","quiet_genic")])
  for (call in overlay_names[-1L]) {
    g[paste0("ov_",call)] <- z[overlay==call,sum(share)]
    g[paste0("ov_",call,"_readable")] <- usable[overlay==call,sum(share)]
  }
  g["hox"] <- hox[genotype==gt,share]
  g
}
controls <- igg_profile("ctrl")
mutants <- igg_profile("mut")
groups <- c(core,"quiet")
tab <- data.table(class=groups,territory=t[groups],IgG_ctrl=controls[groups],IgG_mut=mutants[groups],
   ub_ctrl=mean_profile(ub[genotype=="ctrl"],groups),ub_mut=mean_profile(ub[genotype=="mut"],groups))
tab[,IgG_ctrl_enrich:=IgG_ctrl/territory]
tab[,ub_ctrl_enrich:=ub_ctrl/territory]
tab[,IgG_mut_vs_ctrl_log2:=log2(IgG_mut/IgG_ctrl)]
print(tab)
write_precise(tab,file.path(out,"igg_class_shares.tsv"))

# 26e.2  Ask what remains if the same fraction b is background in both groups ----
# Signal in every nonoverlapping class must stay nonnegative. Use the
# upper limit implied by control shares, then exclude grid points where
# either genotype has a nonpositive residual in any class.
ratios <- tab[class!="quiet",.(class,upper_bound=ub_ctrl/IgG_ctrl)]
print(ratios[order(upper_bound)])
limit <- min(ratios$upper_bound,.999)
candidate <- seq(0,limit,by=.05)
sweep <- rbindlist(lapply(candidate[candidate<limit],function(b) {
  ctrl <- (tab$ub_ctrl-b*tab$IgG_ctrl)/(1-b)
  mut <- (tab$ub_mut-b*tab$IgG_ctrl)/(1-b)
  valid <- all(ctrl[1:7]>0 & mut[1:7]>0)
  delta <- setNames(positive_log_ratio(mut,ctrl),tab$class)
  data.table(b=b,valid=valid,me3_only=delta["me3_only"],quiet=delta["quiet"],active=delta["active"],
             me3_minus_quiet=delta["me3_only"]-delta["quiet"])
}))
write_precise(ratios,file.path(out,"shape_bound.tsv"))
write_precise(sweep,file.path(out,"background_candidates.tsv"))
write_precise(sweep[valid==TRUE,!c("valid")],file.path(out,"igg_background_sweep.tsv"))
print(sweep[,.(valid,domains=me3_only,quiet,b)])

# 26e.3  Compare the spatial profiles after removing the overall level ----
# IgG uses the median across all megabases before intersecting the ub
# map. Its quiet numerator predates the additional local exclusions.
ig <- dcast(windows,chrom+mb~genotype,value.var="share")
ig[,delta:=log2((mut+1e-9)/(ctrl+1e-9))]
ig[,igg_map:=delta-median(delta)]
matched <- merge(maps[,.(chrom,mb,ub_map=H2AK119ubLate)],
                 ig[is.finite(igg_map),.(chrom,mb,igg_map)],by=c("chrom","mb"))
print(matched[,.(n=.N,pearson=cor(ub_map,igg_map),spearman=cor(ub_map,igg_map,method="spearman"))])
write_precise(matched,file.path(out,"igg_megabase_map.tsv"))

# 26e.4  Change the assumed background shape or the quiet reference ----
# Reuse the earlier pair numerator and expected territory, then restrict
# the ub overlays to readable bins. Keep raw observations even when
# the signal-to-noise diagnostic is too unstable to include in its mean.
targets <- c("me3_only","ov_up","ov_down","hox","bivalent","active","me3_only__down",
             "me3_only__up","bivalent__down","me3_only__none","ov_up_readable","ov_down_readable")
anchors <- c("quiet","quiet_inter","quiet_genic")
shapes <- list(territory=t,igg_ctrl=controls)
pair_data <- list()
for (shape_name in names(shapes)) {
  area <- shapes[[shape_name]]
  for (anchor_name in anchors) {
    cols <- c(anchor_name,targets)
    pair_data[[paste(shape_name,anchor_name)]] <- x[,{
      ctrl <- mean_profile(.SD[genotype=="ctrl"],cols)
      mut <- mean_profile(.SD[genotype=="mut"],cols)
      R <- excess_ratio(ctrl,mut,area[cols])
      ratio <- R[targets]
      list(shape=shape_name,anchor=anchor_name,cell=targets,e_ctrl=ctrl[targets]/area[targets],
           R=ratio,R_anchor=R[anchor_name],adj=positive_log_ratio(ratio,R[anchor_name]))
    },by=.(assay,pair,primary)]
  }
}
estimates <- rbindlist(pair_data)
summary <- function(z) {
  z[e_ctrl>=1.5,{
    values <- adj[is.finite(adj)]
    list(mean=mean(values),min=if(length(values))min(values) else NA_real_,
         max=if(length(values))max(values) else NA_real_,count=length(values))
  },by=.(assay,cell,shape,anchor)]
}
means <- rbindlist(list(all=summary(estimates),primary=summary(estimates[primary==TRUE])),idcol="cohort")
print(means[cohort=="primary" & assay=="RING1B_adult" & cell %in% c("hox","ov_up","ov_down") & anchor=="quiet"])
write_precise(estimates,file.path(out,"snr_background_shape.tsv"))
write_precise(means,file.path(out,"snr_background_shape_means.tsv"))
cat("Saved background, regional and paired sensitivity estimates in",out,"\n")
