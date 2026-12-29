# 56_direction/section_56l_aging_and_deletion.R
# Do age and cortical Dnmt3a loss change the gap in the same direction?
# Unit: one common CpG per population, averaged over animals in each group.
# Inputs: 56k chromosome sums on identical positions and 56h sample identities.
# Outputs: 56_direction/tables/same_<cohort>.tsv.gz, *_counts.tsv.gz, *_skipped.tsv and *_fits.rds.
# Working directory: research/R
# Rscript 56_direction/section_56l_aging_and_deletion.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/age_pairs.R")
differences <- list(c("gain","loss"),c("gain_ac_loss","loss_ac_loss"),c("gain_both","gain_neither"))
ratios <- list(p_odds=c("p_forward","p_reverse"),q_odds=c("q_forward","q_reverse"),
              age_odds=c("cross_late","cross_early"))
grouping <- c("cohort","coverage","class_name","group")
read_sums <- function(stage) data.table::fread(file.path(direction_tables,paste0("same_",stage,"_sums.tsv.gz")),
               na.strings="NA",data.table=FALSE,nThread=1)
sums <- read_sums("WGBS")
measurements <- setdiff(names(sums),c(grouping,"screen","chrom","n"))

# 1. One screen, all chromosomes. The early and late columns refer
# to seven and 79 weeks in He. In P39 cortex they instead denote the
# control and conditional knockout. Each group has two mice.
example <- filter(sums,coverage=="1",class_name=="both",group=="gain")
one <- screen_totals(example,c("n",measurements))[["11"]]
print(one[1:3,c("n","early_gap","late_gap","cross_early","cross_late")])
print(c(gap_change=one[1,"difference"]/one[1,"n"],
      log2_ratio=log2(one[1,"cross_late"]/one[1,"cross_early"])))

# 2. Omit a weak group if any of its four screens has fewer than
# 100 sites or a deletion leaves fewer than 50. A zero denominator
# suppresses just the corresponding odds ratio.
within_group <- function(z) {
  info <- z[1,grouping]
  raw <- screen_totals(z,c("n",measurements))
  n <- vapply(raw,function(m) m[,"n"],numeric(20L))
  meta <- data.frame(info,n_min=min(n[1,]),n_max=max(n[1,]))
  if (meta$n_min<100 || min(n)<50)
      return(list(skip=data.frame(meta,issue="insufficient sites")))
  values <- lapply(raw,function(m) {
    v <- m[,-1,drop=FALSE]/m[,1]
    stopifnot(max(abs(v[,"difference"]-v[,"hi_difference"]+v[,"lo_difference"]))<1e-8,
              max(abs(v[,"difference"]-v[,"late_gap"]+v[,"early_gap"]))<1e-8,
              max(abs(v[,"change"]-(v[,"hi_difference"]+v[,"lo_difference"])/2))<1e-8)
    for (arm in c("p","q")) stopifnot(max(abs(rowSums(v[,paste0(arm,c("_more","_less","_equal"))])-1))<1e-9)
    v
  })
  skip <- list()
  for (name in names(ratios)) {
    columns <- ratios[[name]]
    if (!all(vapply(values,function(m) min(m[,columns])>0,TRUE))) {
      skip[[name]] <- data.frame(meta,issue=paste("other probabilities zero for",name))
      next
    }
    values <- lapply(values,function(v) {
      v <- cbind(v,log2(v[,columns[1]]/v[,columns[2]]))
      colnames(v)[ncol(v)] <- name
      v
    })
  }
  full <- do.call(rbind,lapply(values,function(m) m[1,]))
  full[,common_count_fields] <- do.call(rbind,lapply(raw,function(m) m[1,common_count_fields]))
  counts <- data.frame(info[rep(1,4),],screen=age_screens,n=n[1,],full,row.names=NULL)
  list(meta=meta,values=values,counts=counts,skip=bind_rows(skip))
}

# 3. Determine a direct difference within the same genomic deletion
# and assignment. The two arms need their own counts. Leave joint
# minimum and maximum counts empty for these between-group contrasts.
contrast_table <- function(first,second=NULL) {
  values <- first$values
  meta <- first$meta
  other <- ""
  if (!is.null(second)) {
    other <- second$meta$group
    meta$n_min <- meta$n_max <- NA_integer_
    fields <- intersect(colnames(values[[1]]),colnames(second$values[[1]]))
    values <- Map(function(a,b) a[,fields,drop=FALSE]-b[,fields,drop=FALSE],values,second$values)
  }
  summary <- screen_interval(values)
  data.frame(meta[rep(1,nrow(summary)),],other,quantity=summary$measure,summary[,-1],row.names=NULL)
}
for (stage in paired_stages) {
  if (stage!="WGBS") sums <- read_sums(stage)
  keys <- do.call(paste,sums[grouping])
  results <- lapply(split(sums,keys),within_group)
  excluded <- bind_rows(lapply(results,"[[","skip"))
  fits <- Filter(function(x) !is.null(x$values),results)
  by_screen <- bind_rows(lapply(fits,"[[","counts"))
  estimates <- lapply(fits,contrast_table)
  for (left in names(fits)) for (contrast in differences) {
    if (fits[[left]]$meta$group!=contrast[1]) next
    right <- sub(paste0(" ",contrast[1],"$"),paste0(" ",contrast[2]),left)
    if (!right %in% names(fits)) next
    estimates[[paste(left,contrast[2])]] <- contrast_table(fits[[left]],fits[[right]])
  }
  report <- bind_rows(estimates)
  print(filter(report,coverage=="1",class_name=="both",group %in% c("gain","loss"),other=="",
      quantity %in% c("difference","change","age_odds")))
  print(excluded)
  path <- file.path(direction_tables,paste0("same_",stage))
  write_precise(report,paste0(path,".tsv.gz"))
  write_precise(by_screen,paste0(path,"_counts.tsv.gz"))
  write_precise(excluded,paste0(path,"_skipped.tsv"))
  saveRDS(fits,paste0(path,"_fits.rds"))
  cat(stage,nrow(report),"measurements saved under",path,"\n")
}
