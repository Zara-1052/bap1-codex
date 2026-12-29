# 28_redteam/section_28r10_granule_fraction.R
# Do weak granule CPM and a small granule contribution identify the same elements?
# Unit    the fraction of all P63 accessibility hits in an element supplied by mature granule cells
# Inputs  28r05 count panel, 28r09 atlas measurement, overlap and element classification files
# Outputs 28_redteam/tables/claim2_*granule_share.tsv*, source thresholds, corrected labels and alternative boundaries
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r10_granule_fraction.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/element_shares.R")
out <- "28_redteam/tables"
panel <- readRDS(file.path(out,"element_panel.rds"))
elements <- fread(file.path(out,"claim2_elements_access.tsv.gz"))
cre <- fread(file.path(out,"atlas_measurements.tsv.gz"))
hits <- fread(file.path(out,"atlas_overlaps.tsv.gz"))
stopifnot(identical(cre$peak[hits$cre_row],hits$peak))

# 28r10.1  Use counts before dividing each state by its depth ----
# An abundant population can dominate the aggregate even when its
# accessibility per million reads is lower. Sum raw counts across
# overlapping CREs, then take the fraction from mature granule nuclei.
abundance <- hits[within_cap==TRUE,.(granule_counts=sum(cre$g[cre_row]),
                                     all_counts=sum(cre$t[cre_row])),by=id]
measured <- abundance[all_counts>0]
elements[measured,c("granule_share","p63_counts"):=
           list(i.granule_counts/i.all_counts,i.all_counts),on="id"]
summary <- elements[!is.na(granule_share),.(n=.N,mean=mean(granule_share),sd=sd(granule_share),
          minimum=min(granule_share),q25=quantile(granule_share,.25),median=median(granule_share),
          q75=quantile(granule_share,.75),maximum=max(granule_share),
          below_30=sum(granule_share<.3),below_50=sum(granule_share<.5),below_70=sum(granule_share<.7))]
print(summary)
write_precise(summary,file.path(out,"granule_distribution.tsv"))
overlap <- elements[!is.na(granule_share),.(n=.N,below_half=sum(granule_share<.5),
       below_70=sum(granule_share<.7),median_share=median(granule_share)),by=.(celltype,access_group)]
print(overlap[access_group=="granule_off_other_on"])
write_precise(overlap,file.path(out,"granule_assignments.tsv"))

# 28r10.2  Separate what the labels said from what 'cut' included ----
# The original intervals are closed on the right. Their shorthand labels
# assign 0.50 and 0.85 to the wrong side. Correct the labels first.
# A second sensitivity asks what following those printed limits would do.
bounds <- c(-.01,.5,.7,.85,1.01)
historical <- c("<0.5","0.5-0.7","0.7-0.85",">=0.85")
accurate <- c("[0,0.5]","(0.5,0.7]","(0.7,0.85]","(0.85,1]")
group <- cut(elements$granule_share,bounds,right=TRUE,labels=FALSE)
as_printed <- cut(elements$granule_share,bounds,right=FALSE,labels=FALSE)
elements[,share_band:=historical[group]]
write_precise(elements[,.(id,granule_share,p63_counts,share_band)],
              file.path(out,"claim2_element_granule_share.tsv.gz"))
elements[,c("included_range","left_closed_sensitivity"):=list(accurate[group],historical[as_printed])]
boundary <- elements[granule_share %in% c(.5,.7,.85),
              .(id,granule_share,share_band,included_range,left_closed_sensitivity)]
print(head(boundary))
write_precise(boundary,file.path(out,"share_boundary.tsv"))
write_precise(elements[,.(id,granule_share,p63_counts,included_range,left_closed_sensitivity)],
              file.path(out,"share_intervals.tsv.gz"))

# 28r10.3  Require at least 20 elements per band and density quintile ----
compare_bands <- function(labels) {
  membership <- data.table(id=elements$id,ac_density_quintile=elements$acq+1L,granule_share=labels)
  eligible <- membership[!is.na(granule_share),.(n=.N),by=.(granule_share,ac_density_quintile)]
  admitted <- membership[eligible[n>=20L],on=.(granule_share,ac_density_quintile),nomatch=0L]
  admitted[,{
    ub <- share_effect(panel,id,marks["ub"])
    ring <- share_effect(panel,id,marks["ub"],"ring_all")
    ac <- share_effect(panel,id,marks["ac"])
    .(n=.N,ub_body=mean(ub),ub_body_min_date=min(ub),ub_body_max_date=max(ub),
      ub_ring=mean(ring),ac_body=mean(ac))
  },by=.(granule_share,ac_density_quintile)]
}
old <- compare_bands(elements$share_band)
corrected <- compare_bands(elements$included_range)
alternative <- compare_bands(elements$left_closed_sensitivity)
print(corrected)
write_precise(old,file.path(out,"claim2_granule_share.tsv"))
write_precise(corrected,file.path(out,"granule_corrected_labels.tsv"))
write_precise(alternative,file.path(out,"granule_left_closed.tsv"))
comparison <- merge(old,alternative,by=c("granule_share","ac_density_quintile"),all=TRUE,
                    suffixes=c("_historical","_left"))
comparison[,change:=ub_body_left-ub_body_historical]
print(comparison[change!=0 | is.na(change)])
write_precise(comparison,file.path(out,"granule_boundary_changes.tsv"))
cat("Saved abundance-weighted comparisons in",out,"\n")
