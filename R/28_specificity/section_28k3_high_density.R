# 28_specificity/section_28k3_high_density.R
# Were any quiet windows as dense as the upper half of domains?
# Unit: one draw at a quiet genomic span in a two-date selection.
# Inputs: 28i density assignments and addresses.
# Outputs: tables/changes/ high-density membership, support by release
# and the measured gap in density deciles two through four.
# Working directory: research/R
# Rscript 28_specificity/section_28k3_high_density.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- peak_result_dir("28_specificity","tables")
out <- file.path(root,"changes")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
versions <- c("local","fixed","corrected")
tall <- span <- list()

# 28k3.1  Revisit sparse groups even if the old panel omitted their mean ----
# Each new split can move the same window to a different decile.
# Preserve the split-specific count and the distinct physical span count.
for (release in versions) {
  path <- file.path(root,release,"density")
  positions <- fread(file.path(path,"window_overlaps.tsv.gz"))
  assignments <- readRDS(file.path(path,"density_groups.rds"))
  grouped <- fread(file.path(path,"density_strata.tsv"),na.strings="NA")
  for (choice in names(assignments)) {
    definition <- strsplit(choice," ")[[1L]]
    reference <- definition[1L]
    width <- definition[2L]
    packet <- assignments[[choice]]
    for (test in grep("_no_ub_peak$",names(packet),value=TRUE)) {
      label <- strsplit(test," ")[[1L]]
      first <- label[1L]
      type <- sub("_no_ub_peak","",label[2L])
      pool <- positions[ref==reference & null==type & !touch_ub]
      deciles <- as.integer(packet[[test]])
      stopifnot(length(deciles)==nrow(pool))
      pool[,decile:=deciles]
      size <- tabulate(deciles,nbins=10L)
      reported <- grouped[ref==reference & set==label[2L] & sel==first & readable_bp_version==width][order(decile)]
      stopifnot(all(size==reported$n))
      pool[,supported:=size[decile]>=20L]
      dense <- pool[decile>=6L]
      if (nrow(dense)) tall[[paste(release,choice,test)]] <- cbind(release,width,sel=first,dense)
    }
  }
  # Compare only the deciles used in the written contrast. Means use
  # the available splits for each set. Record that denominator explicitly.
  summaries <- fread(file.path(path,"summary.tsv"))
  d <- dcast(summaries[decile %in% 1:3 & set %in% c("peaks","primary_no_ub_peak")],
     ref+readable_bp_version+decile~set,value.var=c("n","held","supported_splits"))
  d[,decile:=decile+1L]
  d[,quiet_minus_peak:=held_primary_no_ub_peak-held_peaks]
  span[[release]] <- cbind(release,d)
}
dense <- rbindlist(tall)
coverage <- dense[,.(assignments=.N,different_spans=uniqueN(.SD,by=c("chrom","start","end")),
            different_draws=uniqueN(.SD,by=c("peak","draw")),splits=uniqueN(sel),
            supported_cells=uniqueN(.SD[supported==TRUE],by=c("sel","decile"))),
            by=.(release,width,ref,null)]
gap <- rbindlist(span)
print(coverage[ref=="q01"])
print(gap[release=="corrected" & readable_bp_version=="corrected_true_bp"])
write_precise(dense,file.path(out,"upper_half_windows.tsv.gz"))
write_precise(coverage,file.path(out,"upper_half_support.tsv"))
write_precise(gap,file.path(out,"density_gap.tsv"))
cat("Saved window addresses and density support in",out,"\n")
