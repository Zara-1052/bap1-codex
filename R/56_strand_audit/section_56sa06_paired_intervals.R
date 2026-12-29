# 56_strand_audit/section_56sa06_paired_intervals.R
# Is a reduced slope specific to normal gains compared with matched stable windows?
# Unit: a paired mouse contrast or the equal-pair mean per standardized score.
# Inputs: 56sa05 full fits and chromosome deletions on the gain and matched sets.
# Outputs: tables/contrasts.tsv and comparison_omissions.tsv.gz.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa06_paired_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/word_regression.R")
fits <- readRDS(file.path(strand_tables,"paired_fits.rds"))
references <- c("1_gain","2_gain","1_matched","2_matched")
summary <- omissions <- list()

# 1. Keep the same chromosome omitted in all four samples. The
# second mouse pair is less covered but still receives half the
# mass in the paired estimate. This is a genomic sensitivity interval.
for (key in names(fits$`1_gain`)) {
  tags <- strsplit(key,":",fixed=TRUE)[[1]]
  v <- lapply(fits[references],function(x) x[[key]]$change)
  stopifnot(all(vapply(v,function(z) identical(rownames(z),c("full",autosomes)),TRUE)))
  first <- v[[1]]-v[[3]]
  second <- v[[2]]-v[[4]]
  comparisons <- list(mean=(v[[1]]+v[[2]])/2,gain_matched_mean=(first+second)/2,
           pair1_gain_matched=first,pair2_gain_matched=second)

  # 2. Form each difference before estimating its variability.
  # This retains the dependence between reference and gain fits.
  for (contrast in names(comparisons)) {
    matrix <- comparisons[[contrast]]
    for (score in colnames(matrix)) {
      values <- matrix[,score]
      id <- data.frame(contrast,measurement=tags[1],model=tags[2],score)
      summary[[length(summary)+1L]] <- data.frame(id,genomic_summary(values))
      omissions[[length(omissions)+1L]] <- data.frame(id,as.list(values),check.names=FALSE)
    }
  }
}
results <- bind_rows(summary)
print(filter(results,model=="joint",score=="A",contrast %in% c("mean","gain_matched_mean")))
write_precise(results,file.path(strand_tables,"contrasts.tsv"))
write_precise(bind_rows(omissions),file.path(strand_tables,"comparison_omissions.tsv.gz"))
cat("Saved",nrow(results),"joint chromosome contrasts in",strand_tables,"\n")
