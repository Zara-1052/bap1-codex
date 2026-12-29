# 25_assays/section_25n_compartment.R
# Would excluding the earlier preparation alter the RING1B compartment result?
# Unit: a same-date numbered pair, optionally matched on PC1 and distance
# to H3K27ac. The two excluded-TLEN and complete releases are separate.
# Inputs: 22f unit effects and matched cells, 25f–h class and Hox summaries.
# Outputs: tables/ring/ compartment, batch and historical comparison tables.
# Working directory: research/R
# Rscript 25_assays/section_25n_compartment.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/compartment_effects.R")
source("25_assays/excess_share.R")
root <- assay_root
out <- file.path(root,"ring")
folders <- c(halfpair="22_ubiquitin/tables/historical/compartment",
             fullpair="22_ubiquitin/tables/compartment")
mapping <- c("260810_pair1"="260810_p1","260810_pair2"="260810_p2","260810_pair3"="260810_p3",
             "260430_pair5"="260430_p4")
early_flag <- c("260810_p3","260430_p4")
strata <- list(all=0:4,"B(q0-1)"=0:1,"mid(q2)"=2L,"A(q3-4)"=3:4)
criteria <- list(all4=names(mapping),"260810_only"=names(mapping)[1:3])

# 25n.1  Compare the same matched cells with or without the fourth pair ----
# Matching gives each H3K27me3 or active stratum its own territory weight.
# Each resulting pair contrast gets one vote. The earlier pair is not
# independent evidence about that preparation's between-animal variance.
joined <- matched <- unadjusted <- list()
for (version_name in names(folders)) {
  folder <- folders[version_name]
  cells <- fread(file.path(folder,"paired_cells.tsv.gz"))[mark=="ring1b"]
  by_pair <- rbindlist(lapply(strata,function(idx)
        cells[pcq %in% idx,.(contrast=weighted.mean(difference,w)),by=.(focal,mark,age,unit)]),idcol="pc")
  by_pair[,pair:=unname(mapping[unit])]
  by_pair[,deleted:=pair %in% early_flag]
  stopifnot(!anyNA(by_pair$pair))
  joined[[version_name]] <- by_pair
  effects <- fread(file.path(folder,"unit_effects.tsv"),na.strings="NA")[
     mark=="ring1b" & table %in% c("quiet_by_PC1q","quiet_by_dist","me3only_by_PC1q","active_by_PC1q")]
  # The unmatched class analysis also retains bins without a PC1 value.
  raw <- fread(file.path(folder,"counts_ring1b.tsv.gz"))[cls!="unreadable" & pc_ref=="adultPC1"]
  raw[,total:=sum(n),by=name]
  classes <- unit_changes(raw,"cls","by_class")$units
  all <- rbindlist(list(effects,classes),fill=TRUE)
  for (choice in names(criteria)) {
    subset <- criteria[[choice]]
    selected <- by_pair[unit %in% subset]
    compare <- selected[,.(mean=mean(contrast),min=min(contrast),max=max(contrast),n_units=.N,
             n_neg=sum(contrast<0),units=paste(sort(unit),collapse=",")),by=.(focal,pc,mark,age)]
    key <- paste(version_name,choice)
    matched[[key]] <- cbind(version=version_name,pairs=choice,compare)
    summary <- all[unit %in% subset,
       .(mean=mean(eff),min=min(eff),max=max(eff),n_units=.N,n_neg=sum(eff<0)),
       by=.(mark,age,table,pcq,dist,cls)]
    unadjusted[[key]] <- cbind(version=version_name,pairs=choice,summary)
  }
}
matches <- rbindlist(matched)
print(matches[focal=="me3_only" & pc=="all"])
x <- rbindlist(joined,idcol="version")
wide <- dcast(x,version+focal+pc~pair,value.var="contrast")
wide[,mean_all4:=rowMeans(.SD),.SDcols=unname(mapping)]
wide[,primary_mean:=rowMeans(.SD),.SDcols=unname(mapping[1:3])]
wide[,deleted_p3_p4:=rowMeans(.SD),.SDcols=early_flag]
wide[,undeleted_p1_p2:=rowMeans(.SD),.SDcols=setdiff(unname(mapping),early_flag)]
write_precise(x,file.path(out,"compartment_by_pair.tsv"))
write_precise(wide,file.path(out,"compartment_means.tsv"))
write_precise(matches,file.path(out,"matched_cohorts.tsv"))
write_precise(rbindlist(unadjusted),file.path(out,"unmatched_cohorts.tsv"))

# 25n.2  Compare historical summaries after the same printed boundaries ----
# This review tabulated all excess ratios, including values the main
# report suppressed for insufficient enrichment. Inspect the flag in
# 25g before interpreting any such class.
raw <- fread(file.path(root,"share/unit_effects.tsv"))[assay=="RING1B_adult" &
         definition=="historical" & route=="pairs" & dedup=="unique" & unit_type=="pair"]
snr <- fread(file.path(root,"excess/snr_diagnostic.tsv"))[assay=="RING1B_adult|pairs" &
             release=="reported" & unit_type=="pair"]
hox <- fread(file.path(root,"pairs/hox_check.tsv"))[assay=="RING1B_adult",
                                              .(unit=pair,hox_raw=log2_share_ratio,hox_scaled=adj_hox)]
plain <- c("me3_only","bivalent","active","ub_other","flank","quiet","ov_up","ov_down",
           "me3_only_minus_quiet","active_minus_quiet","ov_down_minus_quiet")
adjusted <- c("adj_me3_only","adj_active","adj_bivalent","adj_ov_up","adj_ov_down")
raw <- displayed(raw,plain,6)
snr <- displayed(snr,adjusted,5)
select_values <- function(d,cols,origin) {
  x <- melt(d,id.vars="unit",measure.vars=cols,variable.name="quantity",variable.factor=FALSE)
  x[,source:=origin]
}
all <- rbind(select_values(raw,plain,"other_assays unit_effects (raw share)"),
             select_values(snr,adjusted,"other_assays snr_diagnostic (signal-fraction scaled)"),
             select_values(hox,c("hox_raw","hox_scaled"),"hox_pair_effects / hox_snr_check"))
summaries <- rbindlist(lapply(criteria,function(selection)
    all[unit %in% mapping[selection],.(mean=mean(value),min=min(value),max=max(value),
                                      n_units=.N,n_neg=sum(value<0)),by=.(source,quantity)]),idcol="pairs")
print(summaries[quantity %in% c("adj_ov_up","hox_scaled")])
write_precise(summaries,file.path(out,"assay_cohorts.tsv"))
cat("Saved full and historical RING1B cohort comparisons in",out,"\n")
