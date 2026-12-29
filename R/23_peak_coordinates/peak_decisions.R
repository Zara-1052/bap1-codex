# 23_peak_coordinates/peak_decisions.R
# Return the physical test identity shared by two count filters.
# The full-width interval is one-based on the worksheet. Keep the
# zero-based corrected coordinate next to the original workbook value.
test_population <- function(old,new,old_kept,new_kept,mark,support,readable=FALSE) {
  key <- c("chrom","start","end")
  stopifnot(nrow(old)==nrow(new),!anyDuplicated(old,by=key),
      all(old$chrom==new$chrom),all(old$start-1L==new$start),all(old$end==new$end),
      all(old$label==new$label),length(old_kept)==nrow(old),length(new_kept)==nrow(new))
  population <- old[,.(chrom,workbook_start=start,bed_start=new$start,end,label)]
  population[,kept_before:=old_kept]
  population[,kept_after:=new_kept]
  counts <- support[panel==paste0("adult_",mark)]
  index <- counts[population,on=.(chrom,workbook_start,end,label),which=TRUE]
  stopifnot(length(index)==nrow(population),!anyNA(index),!anyDuplicated(index))
  population[,extra_midpoints:=if (readable) counts$added_readable[index] else counts$added[index]]
  if (any(old_kept!=new_kept)) {
    print(head(population[kept_before!=kept_after]))
    stop("The fitted populations differ. Compare these records separately.")
  }
  population
}

# Compare the paired effects and multiple-testing decisions while
# retaining each fit's own BH family. A change of sign can occur far
# below the significance threshold, so retain both kinds of change.
compare_ql <- function(population,before,after,mark,analysis,method,design) {
  m <- readRDS(before)
  n <- readRDS(after)
  old <- m$tested
  new <- n$tested
  kept <- population[kept_before==TRUE]
  stopifnot(nrow(kept)==nrow(old),nrow(kept)==nrow(new),identical(m$design,n$design))
  decisions <- cbind(kept,as_read=old$call,workbook=new$call,
          log2_before=old$logFC,log2_after=new$logFC,FDR_before=old$FDR,FDR_after=new$FDR)
  decisions[,changed_label:=as_read!=workbook]
  decisions[,changed_sign:=sign(log2_before)!=sign(log2_after)]
  decisions[,changed_FDR:=(FDR_before<.05)!=(FDR_after<.05)]
  decisions[,difference:=log2_after-log2_before]
  key <- data.table(mark,analysis,method,design)
  largest <- which.max(abs(decisions$difference))
  summary <- decisions[,.(tested=.N,up_before=sum(as_read=="up"),up_after=sum(workbook=="up"),
      down_before=sum(as_read=="down"),down_after=sum(workbook=="down"),
      changed=sum(changed_label),changed_at_unchanged_count=sum(changed_label & extra_midpoints==0),
      FDR_crossings=sum(changed_FDR),sign_changes=sum(changed_sign),
      max_abs_log2=max(abs(difference)),max_abs_FDR=max(abs(FDR_after-FDR_before)),
      largest_chrom=chrom[largest],largest_start=workbook_start[largest],largest_end=end[largest])]
  crossings <- decisions[changed_label | changed_sign | changed_FDR]
  if (nrow(crossings)) crossings <- cbind(key,crossings) else crossings <- NULL
  list(summary=cbind(key,summary,model_before=before,model_after=after),changes=crossings)
}
