# 22_ubiquitin/section_22g_early_response.R
# At elements with adult H2AK119ub gain and H3K27ac loss, how much of the
# same pattern is present at P12?
# Unit: an adult control H3K27ac consensus interval in one preparation.
# Inputs: 22d peak counts, age and collection labels and readable totals.
# Outputs: tables/temporal, tables/historical/temporal and a comparison
# separating fragment loss from reuse of adult controls.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22g_early_response.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/temporal_effects.R")
out <- "22_ubiquitin/tables"
peaks <- fread(file.path(out,"ac_elements.tsv"))
count_dir <- file.path(out,"counts")
libraries <- fread(file.path(out,"library_key.tsv"),colClasses=list(character="date"))
samples <- libraries[mark %in% c("ub","ac"),.(name=library,mark,age=stage,genotype,date)]
primary <- file.path(out,"temporal")
historical <- file.path(out,"historical/temporal")
readable <- file.path(out,"temporal/readable_only")
scenarios <- list(full=primary, half=historical, restricted=readable)

# 22g.1  Inspect one interval and assembly of a date-specific effect ----
# Only the normal adult H3K27ac BED identifies the regions. Collection
# labels do not establish mouse identity between chromatin assays.
first <- collect_elements(samples,peaks,count_dir)
first_id <- peaks$id[1]
example <- copy(first$metadata)
example[, count:=first$counts[first_id,]]
example[, cpm:=(count+.5)*1e6/readable_total]
print(example[mark=="ub" & age=="adult", .(name,date,genotype,count,readable_total,cpm)])
print(example[mark=="ub" & age=="adult",
              .(effect=log2(mean(cpm[genotype=="mut"]))-log2(mean(cpm[genotype=="ctrl"]))),by=date])

# 22g.2  Fix the eligible population before looking at genotype direction ----
# At least 60 adult counts in each mark, summed across both genotypes.
# The first two versions isolate the half-pair mistake. A third comparison
# restricts both peak numerator and library denominator to readable bins.
ub_dates <- sort(unique(samples[mark=="ub" & age=="adult",date]))
ac_dates <- sort(unique(samples[mark=="ac" & age=="adult",date]))
ub_choices <- combn(ub_dates,2L,simplify=FALSE)
ac_choices <- c(combn(ac_dates,1L,simplify=FALSE),combn(ac_dates,2L,simplify=FALSE))
stopifnot(length(ub_choices)==6L,length(ac_choices)==6L)
all_groups <- list()
for (scenario in names(scenarios)) {
  destination <- scenarios[[scenario]]
  dir.create(destination,recursive=TRUE,showWarnings=FALSE)
  values <- switch(scenario, full=first, half=collect_elements(samples,peaks,count_dir,historical=TRUE),
                   restricted=collect_elements(samples,peaks,count_dir,readable_only=TRUE))
  counts <- values$counts
  meta <- values$metadata
  stopifnot(identical(colnames(counts),meta$name),!anyDuplicated(meta$name))
  cpm <- sweep(counts+.5,2L,meta$readable_total,"/")*1e6
  ub_names <- select_libraries(meta,"ub","adult")
  ac_names <- select_libraries(meta,"ac","adult")
  eligible <- rowSums(counts[,ub_names])>=60 & rowSums(counts[,ac_names])>=60
  cat(scenario,sum(eligible),"of",length(eligible),"adult control elements eligible\n")
  write_precise(cbind(data.table(id=rownames(counts)),as.data.table(counts)),file.path(destination,"peak_counts.tsv.gz"))
  fwrite(meta,file.path(destination,"libraries.tsv"),sep="\t")
  p12_ub <- genotype_effect(cpm,meta,select_libraries(meta,"ub","P12"))
  p12_ac <- genotype_effect(cpm,meta,select_libraries(meta,"ac","P12"))
  effects <- data.table(id=peaks$id,adult_ub=genotype_effect(cpm,meta,ub_names),
                        adult_ac=genotype_effect(cpm,meta,ac_names),p12_ub,p12_ac,
                        ctrl_dev_ub=normal_development(cpm,meta,"ub"),
                        ctrl_dev_ac=normal_development(cpm,meta,"ac"),
                        ctrl_adult_ub_cpm=rowMeans(cpm[,select_libraries(meta,"ub","adult",genotype="ctrl")]),
                        ctrl_adult_ac_cpm=rowMeans(cpm[,select_libraries(meta,"ac","adult",genotype="ctrl")]),
                        base_ok=eligible)
  write_precise(effects,file.path(destination,"element_effects.tsv.gz"))

  # 22g.3  Use all 36 disjoint selection and evaluation splits ----
  # The canonical group has adult ub log2 change ≥0.5 and ac ≤−0.5.
  # Assess both adult effects using only the complementary collections.
  # For the historical replay, normal development includes the adult
  # controls used to choose the group. Keep that overlap separate.
  grouped <- memberships <- list()
  for (su in ub_choices) {
    for (sa in ac_choices) {
      f <- split_elements(cpm,meta,eligible,su,sa,p12_ub,p12_ac)
      j <- length(grouped)+1L
      grouped[[j]] <- f$results
      memberships[[j]] <- data.table(id=peaks$id,split=j,ub_select=f$ub,ac_select=f$ac,group=f$groups)
    }
  }
  roster <- rbindlist(memberships)
  by_group <- rbindlist(grouped,fill=TRUE)
  by_group[, split:=.GRP,by=.(ub_sel,ac_sel)]
  fwrite(unique(by_group[,.(split,ub_sel,ac_sel)]),file.path(destination,"selection_dates.tsv"),sep="\t")
  saveRDS(roster,file.path(destination,"memberships.rds"))
  all_groups[[scenario]] <- copy(by_group)
  display <- copy(by_group)
  if (scenario=="half") display[,c("ctrl_dev_ub","ctrl_dev_ac"):=list(all_dev_ub,all_dev_ac)]
  display[,c("all_dev_ub","all_dev_ac","split"):=NULL]
  write_precise(display,file.path(destination,"heldout_groups.tsv"))
  long <- melt(na.omit(display),id.vars=c("ub_sel","ac_sel","group"),variable.name="quantity",
               variable.factor=FALSE)
  summary <- long[,.(mean=mean(value),min=min(value),max=max(value)),by=.(group,quantity)]
  print(summary[group=="canonical_ubUp_acDown"])
  write_precise(summary,file.path(destination,"heldout_summary.tsv"))

  # 22g.4  The per-date display uses groups defined on all adult data ----
  # It is descriptive for adults. P12 preparations remain independent of
  # adult selection. Preserve the dates instead of pooling them as mice.
  group <- element_groups(effects$adult_ub,effects$adult_ac,eligible)
  groups <- setdiff(group_names,"ubUp_acUp")
  dates <- unique(meta[,.(mark,age,date)])
  rows <- lapply(seq_len(nrow(dates)),function(i) {
    z <- dates[i]
    names <- select_libraries(meta,z$mark,z$age,z$date)
    shift <- genotype_effect(cpm,meta,names)
    rbindlist(lapply(groups,function(label) {
      use <- group==label
      cbind(z,data.table(group=ifelse(label=="canonical_ubUp_acDown","canonical",label),
                         n=sum(use),effect=mean(shift[use])))
    }))
  })
  write_precise(rbindlist(rows),file.path(destination,"effects_by_date.tsv"))
}

# 22g.5  Separate the two corrections without changing selection ----
# Full versus half templates changes the early measurement. All versus
# held-out control dates changes the normal age contrast. The numerator
# sensitivity can also alter membership, so compare it separately.
keys <- c("ub_sel","ac_sel","group","split")
comparison <- merge(all_groups$half,all_groups$full,by=keys,suffixes=c("_half","_full"))
stopifnot(all(comparison$n_full==comparison$n_half))
for (mark in c("ub","ac")) {
  comparison[, (paste0("recovered_p12_",mark)) :=
               get(paste0("p12_",mark,"_full"))-get(paste0("p12_",mark,"_half"))]
  comparison[, (paste0("recovered_dev_",mark)) :=
               get(paste0("all_dev_",mark,"_full"))-get(paste0("all_dev_",mark,"_half"))]
  comparison[, (paste0("heldout_dev_",mark)) :=
               get(paste0("ctrl_dev_",mark,"_full"))-get(paste0("all_dev_",mark,"_full"))]
}
write_precise(comparison,file.path(primary,"temporal_corrections.tsv"))
restriction <- merge(all_groups$full,all_groups$restricted,by=keys,suffixes=c("_all","_readable"))
write_precise(restriction,file.path(primary,"readable_sensitivity.tsv"))
reported <- rbindlist(lapply(names(all_groups),function(k) {
  v <- all_groups[[k]][group=="canonical_ubUp_acDown"]
  data.table(version=k,elements=mean(v$n),early_share_ub=mean(v$p12_ub)/mean(v$adult_ub_heldout),
             early_share_ac=mean(v$p12_ac)/mean(v$adult_ac_heldout),
             ctrl_dev_ub=mean(if(k=="half")v$all_dev_ub else v$ctrl_dev_ub),
             ctrl_dev_ac=mean(if(k=="half")v$all_dev_ac else v$ctrl_dev_ac))
}))
print(reported)
write_precise(reported,file.path(primary,"p12_fraction.tsv"))
cat("Saved temporal comparisons in",primary,"and",historical,"\n")
