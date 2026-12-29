# 22_ubiquitin/temporal_effects.R
# Every column of the input matrices is a preparation. The effects are
# mean log ratios over collection dates, with arithmetic within-date means
# on the offset CPM scale. This differs from the class-share comparison.

# Materialize each site's count vector in the original control BED order.
# The alternative readable-only numerator is retained for a sensitivity
# check. Historical reports counted all midpoints at the nominated peak.
collect_elements <- function(meta,peaks,count_dir,historical=FALSE,readable_only=FALSE) {
  counts <- matrix(NA_integer_,nrow(peaks),nrow(meta),dimnames=list(peaks$id,meta$name))
  depth <- numeric(nrow(meta))
  for (j in seq_len(nrow(meta))) {
    location <- if (historical && meta$age[j]=="P12") file.path(count_dir,"historical") else count_dir
    x <- readRDS(file.path(location,paste0(meta$name[j],".rds")))
    positions <- match(peaks$id,x$peaks$id)
    if (anyNA(positions) || anyDuplicated(x$peaks$id)) stop("Check peak key for ",meta$name[j])
    counts[,j] <- if (readable_only) x$peaks$readable[positions] else x$peaks$n[positions]
    depth[j] <- x$counts$readable_total
  }
  metadata <- copy(meta)
  metadata[,readable_total:=depth]
  list(counts=counts,metadata=metadata)
}

select_libraries <- function(meta,mark,age,dates=NULL,genotype=NULL) {
  use <- meta$mark==mark & meta$age==age
  if (!is.null(dates)) use <- use & meta$date %in% dates
  if (!is.null(genotype)) use <- use & meta$genotype==genotype
  meta$name[use]
}
genotype_effect <- function(cpm,meta,libraries) {
  selected <- meta[meta$name %in% libraries]
  dates <- sort(unique(selected$date))
  by_date <- lapply(dates,function(d) {
    g <- selected[date==d]
    treated <- g$name[g$genotype=="mut"]
    controls <- g$name[g$genotype=="ctrl"]
    if (!length(treated) || !length(controls)) return(NULL)
    log2(rowMeans(cpm[,treated,drop=FALSE])) - log2(rowMeans(cpm[,controls,drop=FALSE]))
  })
  differences <- do.call(cbind,by_date)
  if (is.null(differences)) stop("No collection date has both genotypes")
  rowMeans(differences)
}
normal_development <- function(cpm,meta,mark,dates=NULL) {
  adult <- select_libraries(meta,mark,"adult",dates,"ctrl")
  early <- select_libraries(meta,mark,"P12",genotype="ctrl")
  log2(rowMeans(cpm[,adult,drop=FALSE])) - log2(rowMeans(cpm[,early,drop=FALSE]))
}

# Fixed cutoffs on adult changes. Flat means absolute log2 shift <0.15.
# Keep unclassified elements visible in the membership table.
element_groups <- function(ub,ac,eligible) {
  data.table::fcase(!eligible, "insufficient",
                    ub >= .5 & ac <= -.5, "canonical_ubUp_acDown",
                    ub >= .5 & abs(ac) < .15, "ubUp_acFlat",
                    ac <= -.5 & abs(ub) < .15, "acDown_ubFlat",
                    ub >= .5 & ac >= .5, "ubUp_acUp",
                    abs(ub) < .15 & abs(ac) < .15, "neither",
                    default="other")
}
group_names <- c("canonical_ubUp_acDown","ubUp_acFlat","acDown_ubFlat","ubUp_acUp","neither")

# Recompute the five predeclared groups on the specified selection dates.
# Return the independent test effects and both normal control definitions.
split_elements <- function(cpm,meta,eligible,ub_dates,ac_dates,p12_ub,p12_ac) {
  all_ub <- sort(unique(meta$date[meta$mark=="ub" & meta$age=="adult"]))
  all_ac <- sort(unique(meta$date[meta$mark=="ac" & meta$age=="adult"]))
  held_ub <- setdiff(all_ub,ub_dates)
  held_ac <- setdiff(all_ac,ac_dates)
  ub_select <- genotype_effect(cpm,meta,select_libraries(meta,"ub","adult",ub_dates))
  ac_select <- genotype_effect(cpm,meta,select_libraries(meta,"ac","adult",ac_dates))
  group <- element_groups(ub_select,ac_select,eligible)
  independent <- data.table(
    adult_ub_heldout=genotype_effect(cpm,meta,select_libraries(meta,"ub","adult",held_ub)),
    adult_ac_heldout=genotype_effect(cpm,meta,select_libraries(meta,"ac","adult",held_ac)),
    p12_ub=p12_ub,p12_ac=p12_ac,
    ctrl_dev_ub=normal_development(cpm,meta,"ub",held_ub),
    ctrl_dev_ac=normal_development(cpm,meta,"ac",held_ac),
    all_dev_ub=normal_development(cpm,meta,"ub"),
    all_dev_ac=normal_development(cpm,meta,"ac"))
  rows <- lapply(group_names,function(label) {
    idx <- which(group==label)
    head <- data.table(ub_sel=paste(ub_dates,collapse="|"),ac_sel=paste(ac_dates,collapse="|"),
                       group=label,n=length(idx))
    if (length(idx)<20L) return(head)
    cbind(head,independent[idx,lapply(.SD,mean)])
  })
  list(results=rbindlist(rows,fill=TRUE),groups=group,ub=ub_select,ac=ac_select)
}

# Assigned deciles are zero-based to preserve the original plot join.
# Choose the lower decile for a tie at the internal boundary.
expression_decile <- function(x) {
  breaks <- as.numeric(quantile(x,seq(0,1,length.out=11L),type=7L))
  if (anyDuplicated(breaks)) stop("Repeated decile boundaries, inspect the measurement")
  cut(x,breaks=breaks,include.lowest=TRUE,right=TRUE,labels=FALSE)-1L
}
