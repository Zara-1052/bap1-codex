# 94_chipseeker/section_94c20b_workbook_omissions.R
# How much of each original full-peak test set survives workbook annotation?
# Unit    A full test with a unique one-based chromosome, start and end.
# Inputs  94c01 adult text exports and workbooks, 65c3 appended P12 intervals.
# Outputs 94_chipseeker/tables/{assay_membership.rds,assay_exclusions.tsv,
#         unrepresented_tests.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c20b_workbook_omissions.R

source("94_chipseeker/annotation_files.R")
archive <- readRDS("65_histones/01_runs/tables/appended.rds")
early <- c(P12_H2AK119ub="p12_ub_250823_ap",P12_H3K27ac="p12_ac_261031_fullpeak_ap",
           P12_H3K27me3="p12_me3_261031_fullpeak_ap")

# 1. The adult files use the original full-peak key. For the P12
# runs recover the same key from the earlier release comparison.
# These are gene-independent joins. Repeated summits are allowed.
read_tests <- function(label) {
  if (label %in% names(early)) {
    d <- archive[[early[[label]]]]
    return(data.frame(row=d$row,Peak_Chr=d$chr,Peak_Start=d$start,Peak_End=d$end,
           Summit_Chr=d$summit_chr,Summit_Start=d$summit_start,Summit_End=d$summit_end,
           Fold=d$Fold,FDR=d$FDR))
  }
  d <- read_assay("T",label)
  d[c("row","Peak_Chr","Peak_Start","Peak_End","Summit_Chr","Summit_Start","Summit_End","Fold","FDR")]
}
link_tests <- function(label) {
  d <- read_tests(label)
  x <- read_assay("B",label)
  test <- peak_key(d)
  book <- peak_key(x)
  if (anyDuplicated(test) || anyDuplicated(book) || any(!book %in% test)) {
    print(head(test[duplicated(test)]))
    print(head(book[duplicated(book) | !book %in% test]))
    stop("Check the unique full-peak key in ",label)
  }
  i <- match(test,book)
  present <- !is.na(i)
  missing <- is.na(d$Summit_Chr)
  stopifnot(all(missing==is.na(d$Summit_Start)),all(missing==is.na(d$Summit_End)))
  same <- with(d,Summit_Chr==x$seqnames[i] & Summit_Start==x$start[i] & Summit_End==x$end[i])
  original <- signal_class(d)
  data.frame(label,d,workbook_row=x$row[i],present,missing,same_summit=same,
      primary=d$Peak_Chr %in% primary,cls=original,same_class=original==x$cls[i],
      fold_difference=d$Fold-x$Fold[i],fdr_difference=d$FDR-x$FDR[i])
}
example <- link_tests("P12_H3K27ac")
print(subset(example,!present))
print(with(example,table(present,missing,same_summit,useNA="ifany")))

# 2. Separate a missing appended summit from a summit that the
# workbook did not use. Sum omitted gains and losses directly.
records <- counts <- omitted <- list()
for (label in later) {
  x <- if (label=="P12_H3K27ac") example else link_tests(label)
  records[[label]] <- x
  absent <- x[!x$present,]
  omitted[[label]] <- absent
  counts[[label]] <- data.frame(label,total=nrow(x),workbook=sum(x$present),
       missing_summit=sum(x$missing),omitted_with_summit=sum(!absent$missing),
       omitted_primary=sum(absent$primary),omitted_up=sum(absent$cls=="up"),
       omitted_down=sum(absent$cls=="down"),summit_changed=sum(!x$same_summit,na.rm=TRUE),
       class_changed=sum(!x$same_class,na.rm=TRUE),max_fold=max(abs(x$fold_difference),na.rm=TRUE),
       max_fdr=max(abs(x$fdr_difference),na.rm=TRUE))
}
losses <- do.call(rbind,counts)
print(losses)
saveRDS(records,file.path(table_dir,"assay_membership.rds"))
write_precise(losses,file.path(table_dir,"assay_exclusions.tsv"))
write_precise(do.call(rbind,omitted),file.path(table_dir,"unrepresented_tests.tsv"))
cat("Saved all missing rows and",sum(losses$total),"tested peak identities in",table_dir,"\n")
