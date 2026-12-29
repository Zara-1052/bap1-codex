# 94_chipseeker/section_94c02_summit_assignments.R
# How often is the supplied summit centered outside the peak with that Fold?
# Unit    A full-peak test, its appended summit and the source row of each version.
# Inputs  94c01 generation B annotated workbooks and four adult text reports.
# Outputs 94_chipseeker/tables/{summit_qc.tsv,summit_flags.rds,
#         text_membership.tsv.gz,omitted_rows.tsv,summit_problems.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c02_summit_assignments.R

source("94_chipseeker/annotation_files.R")
example <- "adult_ATAC"

# 1. A narrow peak can have a valid summit whose annotation window
# extends beyond it. Check the center separately from full containment.
# The lab coordinates are one-based inclusive. Both copies of a shared
# window must be flagged, including ties in different change classes.
inspect_window <- function(x) {
  id <- window_key(x)
  x$win_width <- x$end-x$start+1L
  x$peak_width <- x$Peak_End-x$Peak_Start+1L
  x$centre <- x$start+(x$win_width-1L)%/%2L
  x$centre_inside <- with(x,seqnames==Peak_Chr & centre>=Peak_Start & centre<=Peak_End)
  x$window_contained <- with(x,seqnames==Peak_Chr & start>=Peak_Start & end<=Peak_End)
  x$shared_window <- duplicated(id) | duplicated(id,fromLast=TRUE)
  x$replace_window <- x$win_width!=401L | !x$centre_inside
  x
}
atac <- inspect_window(read_assay("B",example))
print(with(atac,table(centre_inside,exact401=win_width==401L,shared_window)))
print(head(subset(atac,replace_window,select=c(row,seqnames,start,end,Peak_Start,Peak_End,centre))))

# 2. Keep all classes distinct. The unit remains a full peak even
# when multiple tests have an identical annotation window.
summary <- function(x,label,cls="all") {
  q <- if (cls=="all") x else x[x$cls==cls,]
  data.frame(source="workbook",label,cls,n=nrow(q),window_401=sum(q$win_width==401L),
        window_other=sum(q$win_width!=401L),centre_outside_peak=sum(!q$centre_inside),
        shared_window=sum(q$shared_window),median_peak_width=median(q$peak_width),
        peak_width_gt_401=sum(q$peak_width>401L))
}
flags <- reports <- excluded <- joins <- list()
for (label in later) {
  x <- inspect_window(read_assay("B",label))
  flags[[label]] <- x
  for (cls in c("all","down","invariant","up"))
    reports[[paste(label,cls)]] <- summary(x,label,cls)

  # 3. The full adult text reports can contain tests without any
  # supplied summit. Report missing summits separately from absence
  # in the workbook. Compare the full coordinate key first.
  if (!label %in% names(text_stems)) next
  full <- read_assay("T",label)
  missing <- is.na(full$Summit_Chr)
  available <- full[!missing,]
  names(available)[match(c("Summit_Chr","Summit_Start","Summit_End"),names(available))] <-
       c("seqnames","start","end")
  q <- inspect_window(available)
  checks <- summary(q,label)
  checks$source <- "text_export"
  checks$n <- nrow(full)
  checks$median_peak_width <- checks$peak_width_gt_401 <- NA_real_
  checks$no_summit <- sum(missing)
  checks$no_summit_up <- sum(missing & full$cls=="up")
  checks$no_summit_down <- sum(missing & full$cls=="down")
  reports[[paste(label,"text")]] <- checks
  a <- peak_key(full)
  b <- peak_key(x)
  stopifnot(!anyDuplicated(b))
  i <- match(a,b)
  joins[[label]] <- data.frame(label,text_row=full$row,workbook_row=x$row[i],missing,
        full[c("Peak_Chr","Peak_Start","Peak_End","Summit_Chr","Summit_Start","Summit_End",
               "Fold","FDR","cls")],in_workbook=!is.na(i),full_key_repeated=duplicated(a) | duplicated(a,fromLast=TRUE))
  absent <- joins[[label]][is.na(i),]
  if (any(!b %in% a)) {print(head(x[!b %in% a,]));stop("Workbook-only peak")}
  excluded[[label]] <- absent
  reports[[paste(label,"missing")]] <- data.frame(source="text_not_in_workbook",label,cls="all",n=nrow(absent))
}
qc <- data.table::rbindlist(reports,use.names=TRUE,fill=TRUE)
positions <- do.call(rbind,joins)
omissions <- do.call(rbind,excluded)
problems <- do.call(rbind,lapply(later,function(label) {
  x <- flags[[label]]
  data.frame(label,n=nrow(x),centre_outside=sum(!x$centre_inside),
      merged=sum(x$win_width!=401L),both=sum(!x$centre_inside & x$win_width!=401L),
      flagged=sum(x$replace_window),percent=100*mean(x$replace_window))
}))
print(problems)
print(with(positions,table(label,missing,in_workbook)))
print(head(subset(omissions,!missing)))
saveRDS(flags,file.path(table_dir,"summit_flags.rds"))
write_precise(qc,file.path(table_dir,"summit_qc.tsv"))
write_precise(positions,file.path(table_dir,"text_membership.tsv.gz"))
write_precise(omissions,file.path(table_dir,"omitted_rows.tsv"))
write_precise(problems,file.path(table_dir,"summit_problems.tsv"))
cat("Saved",nrow(positions),"full-table keys and all summit flags in",table_dir,"\n")
