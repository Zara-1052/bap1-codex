# 28_redteam/section_28r08_marker_overlap.R
# Do acetylated elements overlapping granule-cell markers behave differently?
# Unit    a control acetylated element and any overlapping marker interval
# Inputs  42b clean CRE and state annotations plus the 28r05 panel
# Outputs 28_redteam/tables/claim2_elements.tsv.gz, claim2_celltype.tsv, overlap audit and marker summaries
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r08_marker_overlap.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/element_shares.R")
out <- "28_redteam/tables"
panel <- readRDS(file.path(out,"element_panel.rds"))
elements <- panel$elements[,.(id,chrom,start,end,width,ctrl_adult_ac_cpm,ac_density)]
atlas <- fread("42_lineage/tables/cre_coordinates.tsv.gz",na.strings=c("NA",""))
granule <- c("GC_mature_P63","GC_mature_P14","GC_mature_P4P7","GC_diff_P14","GC_diff_P4P7","GCP_postnatal")
other_cells <- c("Microglia","Oligodendrocyte","OPC","Interneuron_late","astro_Bergmann",
                 "astro_parenchymal","astroblast_GCL","PC","Vascular")

# 28r08.1  Keep both a complete overlap and the historical bounded search ----
# A marker hit assigns a state only if the element hits no competing
# group. P63 accessibility in the next section uses all mapped CREs,
# including those without a marker assignment.
marker <- atlas[!is.na(ref_type) & clean==TRUE]
marker[,group:=fifelse(ref_type %in% granule,"granule",
                       fifelse(ref_type %in% other_cells,"non_recombined","other"))]
print(marker[,.(markers=.N),by=.(group,ref_type)])
source("28_redteam/atlas_hits.R")
overlap <- element_hits(elements,marker,50L)
print(head(overlap))
print(overlap[,.(hits=.N,elements=uniqueN(id)),by=within_cap])
write_precise(overlap,file.path(out,"marker_overlaps.tsv.gz"))
label_elements <- function(hits) {
  groups <- hits[,.(celltype=if (uniqueN(group)==1L) group[1L] else "mixed"),by=id]
  answer <- groups$celltype[match(elements$id,groups$id)]
  answer[is.na(answer)] <- "none"
  answer
}
overlap[,group:=marker$group[cre_row]]
elements[,celltype:=label_elements(overlap[within_cap==TRUE])]
complete <- label_elements(overlap)
changed <- elements[celltype!=complete]
if (nrow(changed)) {
  print(head(changed))
  stop("Extend the unrestricted overlap comparison")
}
print(elements[,.(n=.N),by=celltype])
write_precise(elements,file.path(out,"claim2_elements.tsv.gz"))

# 28r08.2  Compare the same acetylation densities in marker classes ----
# No hit means no annotated clean marker. It need not mean no accessible
# chromatin. Keep the groups omitted because of multiplicity or size.
elements[,ac_density_quintile:=quantile_group(ac_density,5)]
support <- elements[,.(n=.N),by=.(celltype,ac_density_quintile)]
support[,included:=celltype %in% c("granule","non_recombined","none") & n>=20L]
fwrite(support,file.path(out,"marker_support.tsv"),sep="\t")
response_by_mark <- function(ids) {
  estimates <- list(n=length(ids))
  for (key in c("ub","ac","me1")) {
    x <- share_effect(panel,ids,marks[key])
    estimates[[key]] <- mean(x)
    estimates[[paste0(key,"_min")]] <- min(x)
    estimates[[paste0(key,"_max")]] <- max(x)
  }
  estimates
}
tested <- elements[support[included==TRUE],on=.(celltype,ac_density_quintile),nomatch=0L]
effects <- tested[,response_by_mark(id),by=.(celltype,ac_density_quintile)]
print(effects[,.(celltype,ac_density_quintile,n,ub,ac,me1)])
write_precise(effects,file.path(out,"claim2_celltype.tsv"))

# 28r08.3  Give each retained quintile the same weight ----
# Despite the earlier comment about granule weights, the printed
# estimates are unweighted means of the five stratum-specific effects.
standard <- effects[celltype!="none",.(quintiles=.N,ub=mean(ub),ac=mean(ac),me1=mean(me1)),by=celltype]
print(standard)
write_precise(standard,file.path(out,"marker_means.tsv"))
cat("Saved marker assignments, support and effects in",out,"\n")
