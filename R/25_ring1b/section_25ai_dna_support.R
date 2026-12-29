# 25_ring1b/section_25ai_dna_support.R
# Does the adult DNA contrast persist when both extra pairing checks agree?
# Unit    One H2AK119ub- or RING1B-centred summit, counted once within its panel.
# Inputs  25ae individual pair changes, 46a anchors, 46 summit effects and acetylation groups.
# Outputs 25_ring1b/tables/support/ summit_support.rds and the DNA estimates by pair support.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ai_dna_support.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
out <- "25_ring1b/tables/support"
tables <- "46_ring_dna/tables"
peaks <- readRDS(file.path(out,"peak_effects.rds"))
anchors <- as.data.table(readRDS(file.path(tables,"anchors.rds")))
effects <- fread(file.path(tables,"peak_estimates.tsv.gz"),na.strings=c("","NA"))
groups <- fread(file.path(tables,"group_summits.tsv.gz"),na.strings=c("","NA"))
key <- c("panel","row")
for (d in list(anchors,effects,groups)) stopifnot(!anyDuplicated(d,by=key))

# 25ai.1  Keep the panel when matching summit rows ----
# Several H2AK119ub summits can lie inside one full RING1B peak.
# They are distinct DNA measurements but share a support decision.
# A summit with no RING1B test remains missing for these columns.
absent <- effects[!anchors,on=key]
without_group <- effects[!groups,on=key]
print(anchors[!effects,on=key,.N,by=panel])
print(without_group[,.N,by=panel])
if (nrow(absent)) {
  print(head(absent))
  stop("DNA measurements without a summit record")
}
linked <- merge(effects,anchors[,.(panel,row,ring_source_row)],by=key,all.x=TRUE,sort=FALSE)
linked <- merge(linked,groups[,.(panel,row,ctrl_ac,group)],by=key,all.x=TRUE,sort=FALSE)
fields <- c("del_support","del_support_strict","undel_support","p3_support","in_cre",
            "clfc_p1","clfc_p2","clfc_p3","clfc_p4")
j <- match(linked$ring_source_row,peaks$source_row)
stopifnot(all(is.na(j)==is.na(linked$ring_source_row)),nrow(linked)==nrow(effects),
          all(is.na(j) | peaks$call[j]==linked$ring_direction))
linked <- cbind(linked,peaks[j,..fields])
print(linked[,.(summits=.N,untested=sum(is.na(ring_source_row))),by=panel])
print(head(linked[panel=="ub" & ring_direction=="gain" & direction=="gain",
                  .(row,ring_source_row,ctrl_ac,total_adult,clfc_p3,clfc_p4,del_support)]))
saveRDS(linked,file.path(out,"summit_support.rds"))
write_precise(without_group[,.(panel,row,chrom,center)],file.path(out,"missing_group.tsv.gz"))

# 25ai.2  Contrast DNA changes within the H2AK119ub gain panel ----
# Use the average total modified CG change in percentage points.
# Compare to sub-threshold RING1B peaks, excluding untested sites.
# Annotate the support split without changing the count denominator
# or the acetylation label for any summit.
ub <- linked[panel=="ub" & direction=="gain"]
ring <- linked[panel=="ring"]
print(ub[ring_direction=="gain",.(n=.N,peaks=uniqueN(ring_source_row),
                  mean_change=mean(total_adult)),by=.(del_support,ctrl_ac)])
both <- ub$ring_direction=="gain"
support <- list(all_484=both,del_support=both & ub$del_support,
    not_del_support=both & !ub$del_support,del_support_strict=both & ub$del_support_strict,
    undel_support_only=both & ub$undel_support & !ub$del_support,p3_support=both & ub$p3_support)
ring_gain <- ring$direction=="gain"
ring_loss <- ring$direction=="loss"
ring_groups <- list(ring_gain_756=ring_gain,del_support=ring_gain & ring$del_support,
  not_del_support=ring_gain & !ring$del_support,del_support_strict=ring_gain & ring$del_support_strict,
  ring_loss_1008=ring_loss,loss_del_support=ring_loss & ring$del_support,
  loss_not_del_support=ring_loss & !ring$del_support)
stopifnot(!anyNA(unlist(support)),!anyNA(unlist(ring_groups)))
saveRDS(list(ub=ub$row,ring=ring$row,ub_sets=support,ring_sets=ring_groups),
        file.path(out,"summit_sets.rds"))

# 25ai.3  Count RING1B peaks independently of the first panel ----
# The earlier analysis read a nine-significant-digit 46 table.
# Repeat both panels at that boundary and at full precision.
summaries <- list()
for (version in c("full","printed")) {
  y <- ub$total_adult
  z <- ring$total_adult
  if (version=="printed") {
    y <- reported(y,9)
    z <- reported(z,9)
  }
  ref <- ub$ring_direction=="other"
  baseline <- mean(y[ref])
  by_ub <- rbindlist(lapply(names(support),function(name) {
    chosen <- support[[name]]
    ac <- chosen & ub$ctrl_ac %in% TRUE
    other <- chosen & ub$ctrl_ac %in% FALSE
    data.table(frame="ub_gain_summits",set=name,n=sum(chosen),mean_total_adult=mean(y[chosen]),
      minus_ring_below_cutoff=mean(y[chosen])-baseline,n_ctrl_ac=sum(ac),
      mean_total_adult_ctrl_ac=mean(y[ac]),n_other=sum(other),mean_total_adult_other=mean(y[other]),
      n_ring_peaks=uniqueN(ub$ring_source_row[chosen]))
  }))
  below <- data.table(frame="ub_gain_summits",set="ring_below_cutoff",n=sum(ref),mean_total_adult=baseline)
  by_ring <- rbindlist(lapply(names(ring_groups),function(name) {
    chosen <- ring_groups[[name]]
    data.table(frame="ring_summits",set=name,n=sum(chosen),mean_total_adult=mean(z[chosen]),
               n_ring_peaks=uniqueN(ring$ring_source_row[chosen]))
  }))
  summaries[[version]] <- rbind(by_ub,below,by_ring,fill=TRUE)
}
print(summaries$full[,.(frame,set,n,mean_total_adult,n_ring_peaks)])
write_precise(rbindlist(summaries,idcol="version"),file.path(out,"dna_by_support.tsv"))
cat("Saved site-level links and panel-specific estimates in",out,"\n")
