# 94_chipseeker/section_94c14_robustness.R
# Which resolved feature contrasts lose precision or change sign under another definition?
# Unit    One direct difference compared at two geometries or chromosome populations.
# Inputs  94c07 four-category share differences from the workbook generation.
# Outputs 94_chipseeker/tables/{robustness_changes.tsv,all_alternatives.tsv,
#         resolution_summary.tsv,point_reversals.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c14_robustness.R

source("94_chipseeker/population.R")
x <- read_summary("contrasts.tsv.gz")
x <- subset(x,gen=="B" & bins=="coarse")
comparisons <- c("down_minus_inv","up_minus_inv","down_minus_up")
base <- x$geometry=="lab_summit" & x$tss==1000L & x$chromset=="chr1-19,X"
pair <- function(d) paste(d$label,d$category)
reference <- x[base,]
variants <- x[!base,]
i <- match(pair(variants),pair(reference))
stopifnot(!anyNA(i),!anyDuplicated(pair(reference)))

# 1. The original "sign flip" criterion required both intervals to
# exclude zero. Distinguish a change in point-estimate sign from this
# stronger criterion, and retain alternatives that gain resolution.
compare <- function(stat) {
  low <- paste0(stat,"_lo")
  high <- paste0(stat,"_hi")
  d <- data.frame(alt_geometry=variants$geometry,alt_tss=variants$tss,
      alt_chromset=variants$chromset,stat,label=variants$label,category=variants$category,
      lab=reference[[stat]][i],lab_lo=reference[[low]][i],lab_hi=reference[[high]][i],
      alt=variants[[stat]],alt_lo=variants[[low]],alt_hi=variants[[high]])
  d$available <- complete.cases(d)
  d$resolved <- d$lab_lo>0 | d$lab_hi<0
  d$resolved_alt <- d$alt_lo>0 | d$alt_hi<0
  d$point_reversal <- d$lab*d$alt<0
  d$flip <- d$resolved & d$resolved_alt & d$point_reversal
  d$lost <- d$resolved & !d$resolved_alt
  d
}
checks <- do.call(rbind,lapply(comparisons,compare))
print(with(checks,table(resolved,resolved_alt,point_reversal)))
print(head(subset(checks,point_reversal & resolved)))
write_precise(checks,file.path(table_dir,"all_alternatives.tsv"))
write_precise(subset(checks,point_reversal),file.path(table_dir,"point_reversals.tsv"))

# 2. Preserve the historical one-decimal presentation separately
# from the unrounded estimates that determine each decision.
changed <- subset(checks,available & (flip | lost))
result <- with(changed,data.frame(alt_geometry,alt_tss,alt_chromset,stat,label,category,
   lab=round(lab*100,1),lab_ci=sprintf("[%.1f,%.1f]",lab_lo*100,lab_hi*100),
   alt=round(alt*100,1),alt_ci=sprintf("[%.1f,%.1f]",alt_lo*100,alt_hi*100),
   change=ifelse(flip,"sign flip","interval now includes 0")))
first <- checks[!duplicated(checks[c("label","category","stat")]),]
summary <- data.frame(original=nrow(first),resolved=sum(first$resolved),tested=nrow(checks),
    available=sum(checks$available),lost=sum(checks$lost),resolved_flip=sum(checks$flip),
    point_reversal=sum(checks$point_reversal),resolved_to_opposite_point=sum(checks$resolved & checks$point_reversal))
print(summary)
write_precise(result,file.path(table_dir,"robustness_changes.tsv"))
write_precise(summary,file.path(table_dir,"resolution_summary.tsv"))
cat("Saved all alternatives and",nrow(changed),"changes in the historical display in",table_dir,"\n")
