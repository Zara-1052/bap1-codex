# 94_chipseeker/section_94c15_workbook_distances.R
# Can we recover the promoter rule from the workbook distances alone?
# Unit    One original workbook row, retaining contigs before filtering.
# Inputs  94c01 assay rows, 94c02 summit flags, 94c05 returns for comparison.
# Outputs 94_chipseeker/tables/{workbook_rows.rds,window_checks.tsv,
#         distance_bounds.tsv,centre_rules.tsv,unmatched_windows.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c15_workbook_distances.R

source("94_chipseeker/annotation_files.R")
source("94_chipseeker/categories.R")
flags <- readRDS(file.path(table_dir,"summit_flags.rds"))
assay <- "adult_ATAC"
# Retain the secondary review's spelling. Here unchanged and invariant
# mean a tested peak whose FDR did not fall below 0.05.
features <- c("Promoter","ExonUTR","Intron","Distal")

# 1. Work directly from each original annotation string. Use a fifth
# class until we know that the four headings exhaust the workbook.
read_feature <- function(x) {
  feature <- rep("OTHER",length(x))
  feature[startsWith(x,"Promoter")] <- "Promoter"
  feature[startsWith(x,"5' UTR") | startsWith(x,"3' UTR") | startsWith(x,"Exon")] <- "ExonUTR"
  feature[startsWith(x,"Intron")] <- "Intron"
  feature[startsWith(x,"Downstream") | startsWith(x,"Distal Intergenic")] <- "Distal"
  feature
}
workbook <- function(label) {
  x <- read_assay("B",label)
  stopifnot(!anyNA(x$annotation),!anyNA(x$distanceToTSS))
  x$cat <- read_feature(x$annotation)
  x$cls <- ifelse(x$FDR<threshold,ifelse(x$Fold>0,"up","down"),"unchanged")
  x$prom1 <- x$cat=="Promoter"
  x$prom3 <- abs(x$distanceToTSS)<=3000L
  x$cat3 <- ifelse(x$prom3,"Promoter",x$cat)
  x$primary <- x$seqnames %in% primary
  x$peak_width <- x$Peak_End-x$Peak_Start+1L
  # The independent calculation uses start + 200 even when the
  # summit window is merged. Compare with the true midpoint from 94c02.
  x$fixed <- x$start+200L
  x$merged <- x$end-x$start+1L!=401L
  x$outside <- with(x,seqnames!=Peak_Chr | fixed<Peak_Start | fixed>Peak_End)
  x$flagged <- x$merged | x$outside
  x
}
atac <- workbook(assay)
print(with(atac,table(cat,cls)))
print(with(atac,table(merged,outside,flagged)))
print(head(subset(atac,merged,select=c(row,seqnames,start,end,fixed,Peak_Start,Peak_End))))

# 2. Check the entire workbook, including any row later dropped by the
# annotation tool. The sharp edge of the unsplit Promoter label at
# 1,000 bp distinguishes a narrow rule from a wider unsplit category.
tests <- bounds <- centres <- rows <- excluded <- list()
for (label in later) {
  d <- if (label==assay) atac else workbook(label)
  rows[[label]] <- d
  dist <- d$distanceToTSS
  ad <- abs(dist)
  prom <- d$prom1
  tests[[label]] <- data.frame(label,rows=nrow(d),
       promoter_labels=paste(sort(unique(d$annotation[prom])),collapse="|"),
       n_prom=sum(prom),prom_absdist_max=max(ad[prom]),
       nonprom_absdist_le1000=sum(!prom & ad<=1000L),
       nonprom_absdist_1000_3000=sum(!prom & ad>1000L & ad<=3000L),
       other_cat_rows=sum(d$cat=="OTHER"),chroms_outside=sum(!d$primary),
       win_not_401=sum(d$merged),centre_outside_peak=sum(d$outside))
  bounds[[label]] <- data.frame(label,min_promoter=min(dist[prom]),max_promoter=max(dist[prom]),
       other_to_1999=sum(!prom & ad<=1999L),just_outside=sum(!prom & ad>1000L & ad<=1100L),
       other_to_1000=sum(!prom & ad<=1000L),within_3000=sum(d$prom3))
  original <- flags[[label]]
  stopifnot(identical(d$row,original$row))
  centres[[label]] <- data.frame(label,fixed_outside=sum(d$outside),
       midpoint_outside=sum(!original$centre_inside),
       different_outside=sum(d$outside==original$centre_inside),
       fixed_flags=sum(d$flagged),midpoint_flags=sum(original$replace_window),
       different_exclusions=sum(d$flagged!=original$replace_window))

  # 3. Use the returned IDs to check the wider-distance rule for each
  # corresponding test. Preserve missing annotations before comparing.
  for (tss in windows) {
    x <- readRDS(labeled_path(paste0("B_",label,"_lab_summit"),tss))
    i <- match(d$row,x$row)
    absent <- is.na(i)
    if (any(absent)) excluded[[paste(label,tss)]] <-
        data.frame(label,tss,d[absent,c("row","seqnames","start","end","annotation","distanceToTSS","primary")])
    returned <- !absent
    test <- if (tss==1000L) prom else d$prom3
    changed <- test[returned]!=as.logical(x$promoter_any[i[returned]])
    if (any(changed)) {
      print(head(d[which(returned)[changed],]))
      stop("Distance-based and reannotated promoter memberships differ")
    }
    cat(label,tss,"bp,",sum(returned),"of",nrow(d),"rows returned,",
        sum(test),"promoters including all contigs\n")
  }
}
print(do.call(rbind,bounds))
print(do.call(rbind,centres))
print(do.call(rbind,excluded))
saveRDS(rows,file.path(table_dir,"workbook_rows.rds"))
write_precise(do.call(rbind,tests),file.path(table_dir,"window_checks.tsv"))
write_precise(do.call(rbind,bounds),file.path(table_dir,"distance_bounds.tsv"))
write_precise(do.call(rbind,centres),file.path(table_dir,"centre_rules.tsv"))
write_precise(do.call(rbind,excluded),file.path(table_dir,"unmatched_windows.tsv"))
cat("Saved distance and exclusion checks in",table_dir,"\n")
