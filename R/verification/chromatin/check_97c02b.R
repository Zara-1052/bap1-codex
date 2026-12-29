source("verification/chromatin/discussion/check_display.R")

pooled <- fresh("cross_pooled")
a <- read_source("../investigations/ub_composition/results/lab_scale_other_marks.tsv")
compare_printed("97c02b_pooled",pooled,a[mark %in% pooled$mark & class %in% pooled$class],c("mark","class"),
                "%.3f",quantities=c("lab_scale_pooled","share_scale_pooled"))
src <- "../reviews/opus_audit/crossmark_diffbind/verify/results"
x <- fresh("cross_shares")
b <- read_source(file.path(src,"class_counts_verify.tsv"))
fields <- intersect(names(x),names(b))
compare_tables("97c02b_counts",x[,..fields],b[mark %in% x$mark,..fields],c("sample","mapq"))
d <- fresh("cross_dates")
z <- read_source(file.path(src,"excess_by_date_verify.tsv"))
# Unrounded count ratios over up to two libraries on each date.
compare_tables("97c02b_dates",d,z,c("mark","mapq","date"),
      setdiff(names(z),c("mark","mapq","date")),atol=1e-12,
      thresholds=list(target=0,excess_vs_flank=0,excess_vs_remote=0))
print(pooled)
print(fresh("cross_means"))
stopifnot(grepl("attenuated",passage("N213"),fixed=TRUE),
          grepl("exaggerated",passage("N214"),fixed=TRUE),
          grepl("unmarked",passage("N215"),fixed=TRUE))

