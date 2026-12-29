# 28_prc2/section_28ab_antibody_gate.R
# Do the antibodies enrich the expected domains enough to interpret a
# mutant comparison? Does the preparation resemble the August controls?
# Unit: one library and its control-defined chromatin classes.
# Inputs: 28aa segment areas, 22a labels and 25f fragment enrichment.
# Outputs: tables/ enrichment, gate and preparation decisions. There
# is no genotype contrast for antibodies that failed the gate.
# Working directory: research/R
# Rscript 28_prc2/section_28ab_antibody_gate.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
root <- peak_result_dir("28_prc2","tables")
libraries <- fread(file.path(root,"libraries.tsv"),colClasses=list(character="preparation"))
segments <- as.data.table(readRDS(file.path(overlay_root,"segments.rds")))
fragments <- fread("25_assays/tables/share/library_enrichment.tsv",colClasses=list(character="date"))
classes <- class_names[1:7]
minimum <- 2
minimum_correlation <- .8
minimum_bivalent <- 5

# 28ab.1  Express signal as enrichment over the readable territory ----
# A 50 bp bin belongs to one class and at most one ub overlay.
# The overlay and active subsets below can overlap class totals.
# Use every readable segment, including those with no coverage.
sets <- setNames(lapply(0:6,function(code)which(segments$lab==code)),classes)
sets$quiet <- which(segments$lab<=1L)
sets$ov_up <- which(segments$ovl==1L)
sets$ov_down <- which(segments$ovl==2L)
sets$ov_invariant <- which(segments$ovl==3L)
sets$active_up <- which(segments$lab==4L & segments$ovl==1L)
sets$active_none <- which(segments$lab==4L & segments$ovl==0L)
sets$active_inv <- which(segments$lab==4L & segments$ovl==3L)
territory <- vapply(sets,function(rows)sum(segments$n_bins[rows]),numeric(1L))
fraction <- territory/sum(segments$n_bins)
stopifnot(sum(territory[classes])==sum(segments$n_bins),all(fraction>0))

# Start with one control. Its coverage multiplier cancels in the share,
# but duplicate reads and fragment geometry remain part of this assay.
first <- readRDS(file.path(root,"area/EZH2_ctrl1.rds"))
region <- sets$me3_only
domain_share <- sum(first[region])/sum(first)
cat("EZH2 control 1 domain signal share",domain_share,"territory",fraction["me3_only"],
        "enrichment",domain_share/fraction["me3_only"],"\n")
records <- list()
for (lib in libraries$library) {
  x <- readRDS(file.path(root,"area",paste0(lib,".rds")))
  stopifnot(length(x)==nrow(segments),all(is.finite(x)),sum(x)>0)
  signal <- vapply(sets,function(rows)sum(x[rows]),numeric(1L))
  share <- signal/sum(x)
  records[[lib]] <- data.table(library=lib,group=names(sets),n_bins=territory,
                   territory=fraction,area=signal,total=sum(x),share,enrichment=share/fraction)
}
long <- rbindlist(records)
wide <- dcast(long,library~group,value.var="enrichment")
enrichment <- merge(libraries[,.(library,antibody,genotype,animal)],wide,by="library",all.x=TRUE)
stopifnot(!anyNA(enrichment))
write_precise(long,file.path(root,"territory.tsv"))
write_precise(enrichment,file.path(root,"enrichment.tsv"))

# 28ab.2  Both controls must pass both thresholds ----
# Keep the August tracks as positive controls on the measurement.
# A failed May antibody gives no interpretable occupancy comparison.
controls <- enrichment[genotype=="ctrl"]
controls[,me3_ok:=me3_only>=minimum]
controls[,bivalent_ok:=bivalent>=minimum]
gate <- controls[,.(min_ctrl_me3_only=min(me3_only),min_ctrl_bivalent=min(bivalent),
              pass=all(me3_ok & bivalent_ok)),by=antibody]
print(gate)
write_precise(controls,file.path(root,"control_decisions.tsv"))
write_precise(gate,file.path(root,"gate.tsv"))
range <- long[libraries,on="library"][group %in% classes,
      .(min=min(enrichment),max=max(enrichment)),by=.(antibody,group)]
write_precise(range,file.path(root,"enrichment_ranges.tsv"))

# 28ab.3  Compare the May preparation with the August reference ----
# For each control in May, compare the seven log enrichments to the
# log of the August mean. The reference in this diagnostic is based
# on unique fragments. Retain its original six significant digits.
eligible <- fragments[definition=="historical" & assay=="RING1B_adult" &
            genotype=="ctrl" & date=="260810"]
first_route <- eligible[!duplicated(sample)]
stopifnot(nrow(first_route)==3L,all(first_route$dedup=="unique"),all(first_route$route=="pairs"))
columns <- paste0("e_",classes)
reference <- as.matrix(first_route[,..columns])
historical <- matrix(as.numeric(sprintf("%.6g",reference)),nrow=3L,dimnames=dimnames(reference))
mean_profile <- log(colMeans(historical))
may <- controls[antibody=="RING1B"]
profile <- as.matrix(may[,..classes])
agreement <- apply(log(profile),1L,cor,y=mean_profile,method="spearman")
unrounded <- apply(log(profile),1L,cor,y=log(colMeans(reference)),method="spearman")
comparison <- may[,.(library,spearman_vs_260810=agreement,bivalent,me3_only,active)]
comparison[,pass:=spearman_vs_260810>=minimum_correlation & bivalent>=minimum_bivalent]
print(comparison)
write_precise(comparison,file.path(root,"prep_check.tsv"))
write_precise(data.table(group=classes,historical_mean=exp(mean_profile),full_mean=colMeans(reference)),
              file.path(root,"positive_profile.tsv"))
write_precise(data.table(library=may$library,historical=agreement,full=unrounded),
              file.path(root,"profile_precision.tsv"))
cat("May antibodies meeting their control gate",sum(gate[antibody!="POS_RING1B_260810",pass]),"\n")
cat("Saved antibody and preparation checks in",root,"\n")
