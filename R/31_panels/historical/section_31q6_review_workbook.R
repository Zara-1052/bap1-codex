# 31_panels/historical/section_31q6_review_workbook.R
# How do I locate a particular revised comparison beside its historical estimate?
# Unit    a panel cell or one fixed-width placement comparison
# Inputs  31q5 workbook.tsv and placement.tsv, historical workbook formatting
# Outputs 31_panels/historical/staging/Hi-C-comparisons.xlsx
# Working directory research/R
# Rscript 31_panels/historical/section_31q6_review_workbook.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
out <- "31_panels/historical/staging"
comparisons <- fread(file.path(out,"workbook.tsv"),na.strings="NA")
placements <- fread(file.path(out,"placement.tsv"))
print(comparisons[,.(rows=.N,finest=sum(!is.na(finest_n)),reversed=sum(changed_sign)),by=panel])
stopifnot(nrow(placements)==24L,!anyDuplicated(placements,by=c("query","target")))
print(comparisons[panel=="2E" & query=="K27ac_up" & target=="loops_up",
                  .(archived_log2OR,archived_z,log2OR,finest_log2OR)])

# 31q6.1  Export the 31q5 calculations with the original sheet formatting ----
# Columns seven and ten hold fractions. Excel displays them as
# percentages. Only sheet 2E has the extra finest-coordinate columns.
# The Python component supplies the earlier openpyxl formatting.
reticulate::source_python("31_panels/historical/format_workbook.py")
save_historical_workbook(out)
cat("Saved historical comparisons in",file.path(out,"Hi-C-comparisons.xlsx"),"\n")
