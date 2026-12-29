# 28_redteam/section_28r09_mature_accessibility.R
# Do the same gains occur when granule cells have weak accessibility?
# Unit    an element overlapping P63 atlas CREs, grouped by maximum CPM per state
# Inputs  42a raw atlas counts and sample depths, 42b mapped CREs, 28r08 elements
# Outputs 28_redteam/tables/claim2_elements_access.tsv.gz, claim2_granule_access.tsv and CRE overlaps
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r09_mature_accessibility.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/element_shares.R")
source("28_redteam/atlas_hits.R")
out <- "28_redteam/tables"
atlas <- "42_lineage/tables"
panel <- readRDS(file.path(out,"element_panel.rds"))
elements <- fread(file.path(out,"claim2_elements.tsv.gz"))
cre <- fread(file.path(atlas,"cre_coordinates.tsv.gz"),select=c("chrom","start","end","order","peak"))
samples <- fread(file.path(atlas,"samples.tsv"))
counts <- readRDS(file.path(atlas,"counts.rds"))
stopifnot(identical(colnames(counts),samples$key_id),all(colSums(counts)==samples$access_counts),
          identical(rownames(counts)[cre$order+1L],cre$peak))
# The sample key uses 'parenhymal'. The marker file in 28r08 spells
# the name 'parenchymal'. Here use the actual sample field verbatim.
other_types <- c("Interneuron_late","Microglia","OPC","Oligodendrocyte","PC",
                 "Vascular","astro_Bergmann","astro_parenhymal")

# 28r09.1  Normalize each state by its own depth over every CRE ----
# Pool females and males, then ask whether at least one of the other
# eight states reaches a stronger maximum than the granule state.
p63 <- which(samples$Dev_stage=="P63")
granule <- p63[samples$Cell_type[p63]=="GC_mature_P63"]
print(samples[p63,.(cells=sum(n),counts=sum(access_counts)),by=Cell_type])
cpm <- function(cell_type) {
  use <- p63[samples$Cell_type[p63]==cell_type]
  if (!length(use)) stop("Missing type ",cell_type)
  rowSums(counts[,use,drop=FALSE])*1e6/sum(samples$access_counts[use])
}
granule_cpm <- cpm("GC_mature_P63")
other_cpm <- Reduce(pmax,lapply(other_types,cpm))
total <- rowSums(counts[,p63,drop=FALSE])
granule_total <- rowSums(counts[,granule,drop=FALSE])
represented <- data.table(granule_nuclei=sum(samples$n[granule]),total_nuclei=sum(samples$n[p63]),
           granule_counts=sum(granule_total),all_counts=sum(total),granule_fraction=sum(granule_total)/sum(total))
print(represented)
write_precise(represented,file.path(out,"p63_depth.tsv"))
key <- cre$order+1L
cre[,c("gran","other","g","t"):=list(granule_cpm[key],other_cpm[key],granule_total[key],total[key])]
write_precise(cre,file.path(out,"atlas_measurements.tsv.gz"))

# 28r09.2  Take each maximum over the element's overlapping CREs ----
# The two maxima can occur at different CREs. A missing value means
# there was no accessible CRE in the atlas interval file.
hits <- element_hits(elements,cre,60L)
print(hits[,.(hits=.N,elements=uniqueN(id)),by=within_cap])
write_precise(hits,file.path(out,"atlas_overlaps.tsv.gz"))
if (any(!hits$within_cap)) stop("Compare full and historical overlaps at ",hits[within_cap==FALSE,id[1L]])
maxima <- hits[,.(gran_cpm=max(cre$gran[cre_row]),other_cpm=max(cre$other[cre_row])),by=id]
elements[maxima,c("gran_cpm","other_cpm"):=list(i.gran_cpm,i.other_cpm),on="id"]
bounds <- quantile(elements$gran_cpm,c(.25,.50),na.rm=TRUE)
print(bounds)
elements[,access_group:=fifelse(is.na(gran_cpm),"no_cre","intermediate")]
elements[gran_cpm<bounds[1L] & other_cpm>=4*pmax(.001,gran_cpm),access_group:="granule_off_other_on"]
elements[gran_cpm>bounds[2L],access_group:="granule_on"]
# Retain the source file's zero-based quintile number only in the
# element-level export. Summaries below count quintiles from 1.
elements[,acq:=quantile_group(ac_density,5)-1L]
print(elements[,.(n=.N),by=access_group])
write_precise(elements,file.path(out,"claim2_elements_access.tsv.gz"))

# 28r09.3  Test element bodies and their two flanking 2 kb rings ----
access_effects <- function(ids) {
  result <- list()
  for (key in c("ub","ac","me1")) {
    body <- share_effect(panel,ids,marks[key],"body_all")
    ring <- share_effect(panel,ids,marks[key],"ring_all")
    result[[paste0(key,"_body")]] <- mean(body)
    result[[paste0(key,"_ring")]] <- mean(ring)
    if (key=="ub") {
      result$ub_body_min <- min(body)
      result$ub_body_max <- max(body)
    }
  }
  result
}
support <- elements[,.(n=.N),by=.(access_group,acq)]
print(support[n<25L])
eligible <- elements[support[n>=25L],on=.(access_group,acq),nomatch=0L]
effects <- eligible[,c(list(n=.N,median_gran_cpm=median(gran_cpm,na.rm=TRUE),
              median_other_cpm=median(other_cpm,na.rm=TRUE)),access_effects(id)),
              by=.(group=access_group,ac_density_quintile=acq+1L)]
print(effects[ac_density_quintile %in% c(1L,5L),.(group,ac_density_quintile,n,ub_body,ub_ring)])
write_precise(effects,file.path(out,"claim2_granule_access.tsv"))
cat("Saved atlas availability and pooled effects under",out,"\n")
