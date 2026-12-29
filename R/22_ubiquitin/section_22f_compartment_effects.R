# 22_ubiquitin/section_22f_compartment_effects.R
# Does quiet chromatin look like an H3K27me3 domain when both occupy the
# same ground along the compartment and acetylation-distance axes?
# Unit: a library share within a compartment × distance cell. Experimental
# blocks are dates for public studies and same-run pairs for RING1B.
# Inputs: 22c territory, 22d class counts under both fragment definitions.
# Outputs: tables/compartment and tables/historical/compartment, plus
# tables/compartment_correction.tsv.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22f_compartment_effects.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/compartment_effects.R")
out <- "22_ubiquitin/tables"
count_dir <- file.path(out,"counts")
territory <- fread(file.path(out,"territory_bins.tsv"))
libraries <- fread(file.path(out,"library_key.tsv"),colClasses=list(character=c("unit","date")))
# The original comparison had P12 H3K27me3 only. Apply the same cohort
# here, including the earlier RING1B pair when replaying the archival table.
libraries <- libraries[!(stage=="adult" & mark=="me3")]
main <- file.path(out,"compartment")
previous <- file.path(out,"historical/compartment")

# 22f.1  Form the same library-specific denominators in both references ----
# The underlying counts include bins without a PC measurement. These enter
# the all-readable library denominator but are dropped for PC1 strata.
for (historical in c(FALSE,TRUE)) {
  destination <- if (historical) previous else main
  dir.create(destination,showWarnings=FALSE,recursive=TRUE)
  cells <- rbindlist(lapply(seq_len(nrow(libraries)),function(i)
    expand_counts(libraries[i],count_dir,historical)))
  for (k in unique(cells$mark))
    fwrite(cells[mark==k],file.path(destination,paste0("counts_",k,".tsv.gz")),sep="\t")
  readable <- cells[cls!="unreadable"]
  totals <- dcast(readable,name~pc_ref,value.var="n",fun.aggregate=sum)
  stopifnot(all(totals$adultPC1==totals$P13PC1))
  readable[, total:=totals$adultPC1[match(name,totals$name)]]
  adult <- readable[pc_ref=="adultPC1"]
  p13 <- readable[pc_ref=="P13PC1"]
  quiet <- adult[cls %in% c("quiet_inter","quiet_genic")]
  initial <- quiet[mark=="ub" & age=="adult" & pcq==0L,
                   .(quiet_B_share=sum(n)/total[1]),by=.(name,unit,genotype)]
  print(initial)

  # 22f.2  Compare compartment or distance alone before matching both ----
  # The historical summaries contain nonempty count cells only. Keep the
  # exact cells used in each fit and show which blocks had both genotypes.
  grouped <- quiet[pcq>=0L]
  grouped[, pcAB:=fcase(pcq>=3L,"A",pcq<=1L,"B",default="mid")]
  analyses <- list(
    unit_changes(grouped,"pcq","quiet_by_PC1q"),
    unit_changes(quiet,"dist","quiet_by_dist"),
    unit_changes(grouped,c("dist","pcAB"),"quiet_dist_x_AB"),
    unit_changes(adult[cls=="me3_only" & pcq>=0L],"pcq","me3only_by_PC1q"),
    unit_changes(adult[cls=="active" & pcq>=0L],"pcq","active_by_PC1q"),
    unit_changes(p13[cls %in% c("quiet_inter","quiet_genic") & pcq>=0L],"pcq","quiet_by_P13PC1q")
  )
  by_unit <- rbindlist(lapply(analyses,"[[","units"),fill=TRUE)
  summary <- rbindlist(lapply(analyses,"[[","summary"),fill=TRUE)
  write_precise(by_unit,file.path(destination,"unit_effects.tsv"))
  write_precise(summary,file.path(destination,"summary.tsv"))
  print(summary[mark=="ub" & age=="adult" & table=="quiet_by_PC1q"])

  # 22f.3  Give a matched stratum the territory of the focal class ----
  # A positive value now means a larger relative rise in the focal class
  # than in quiet chromatin of comparable compartment and distance.
  matched <- match_compartment(adult,territory)
  print(matched$summary[mark=="ub" & age=="adult" & focal=="me3_only"])
  write_precise(matched$matches,file.path(destination,"paired_cells.tsv.gz"))
  write_precise(matched$summary,file.path(destination,"matched_contrasts.tsv"))
}

# 22f.4  Isolate the consequences of counting the missing templates ----
old <- fread(file.path(previous,"matched_contrasts.tsv"))
current <- fread(file.path(main,"matched_contrasts.tsv"))
changes <- merge(old,current,by=c("focal","pc","mark","age"),suffixes=c("_half","_all"))
stopifnot(nrow(changes)==nrow(current),nrow(old)==nrow(current))
changes[, difference:=mean_all-mean_half]
changes[, reversed:=sign(mean_all)!=sign(mean_half)]
print(changes[,.(largest=max(abs(difference)),reversals=sum(reversed)),by=.(age,mark)])
write_precise(changes,file.path(out,"compartment_correction.tsv"))
cat("Saved date and same-run pair contrasts in",main,"and",previous,"\n")
