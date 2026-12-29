# Rscript verification/external/check_68no05.R
# Trace the per-mouse values back to the prose, the figure source,
# the earlier archived estimates and both new calculation paths.
source("verification/external/nano_compare.R")
source("68_orientation/oriented_rates.R")
dir <- "68_orientation/historical"
keys <- c("pattern","arm","channel")
fields <- c("preferred","partner","difference","lo","hi","CBM2","CBM3")
# The original averaged 10-digit per-screen rates. Allow at most
# 6e-9 points absolute error after that export, including at zero.
check <- compare_nano("68_orientation/figures","orientation_figure.tsv",keys,fields,6e-9,5.1e-10)
source <- read_tsv(file.path(orientation_tables,"strand_rates.tsv"))
text <- readLines("../investigations/nanopore/strand.md")
lines <- grep("^\\| (Same|Opposite) \\| (Gain|Loss) \\|",text,value=TRUE)
stopifnot(length(lines)==4L)
# Confirm that the quoted table propagated into all 3 historical
# notebook products. The originals remain unchanged.
paths <- c("../notebook/Sources/05 - Investigations/Nanopore/Study - Nanopore - Strand.md",
     file.path("../notebookLM",c("v1","v2"),"Study - Nanopore - Collection 01.md"))
for (file in paths) stopifnot(all(lines %in% readLines(file)))
reported <- dplyr::bind_rows(lapply(lines,function(line) {
  values <- trimws(strsplit(line,"|",fixed=TRUE)[[1]])
  number <- function(x) as.numeric(strsplit(gsub("−","-",x,fixed=TRUE),"[^0-9.+-]+")[[1]])
  gap <- number(values[4])
  mouse <- number(values[7])
  data.frame(pattern=if (values[2]=="Same") "both" else "opposed",arm=tolower(values[3]),
     T=gap[1],lo=gap[2],hi=gap[3],M=number(values[5]),H=number(values[6]),CBM2=mouse[1],CBM3=mouse[2])
}))
columns <- c("T","lo","hi","M","H","CBM2","CBM3")
audit <- dplyr::bind_rows(lapply(columns,function(field) {
   stopifnot(all(source$arm==reported$arm),all(source$pattern==reported$pattern))
   estimate <- source[[field]]
   old <- reported[[field]]
   corrected <- as.numeric(sprintf("%.2f",estimate))
   data.frame(source[c("pattern","arm")],field,reported=old,estimate,corrected,
      difference=corrected-old,changed=old!=corrected,sign_changed=sign(estimate)!=sign(old))
}))
write_precise(audit,file.path(dir,"strand_report_check.tsv"))
print(subset(audit,changed))
# The direct point comparisons use integer signs, including ties.
signs <- read_tsv(file.path(orientation_tables,"strand_signs.tsv"))
quoted <- grep("^\\| (Same|Opposite) preferences, ",text,value=TRUE)
stopifnot(length(quoted)==4L)
for (i in seq_along(quoted)) {
  s <- strsplit(gsub(",","",quoted[i],fixed=TRUE),"|",fixed=TRUE)[[1]]
  numbers <- as.numeric(trimws(unlist(strsplit(s[3:5],"/",fixed=TRUE))))
  stopifnot(all(numbers[seq(2,6,2)]==signs$n[i]),
       all(numbers[seq(1,5,2)]==unlist(signs[i,c("T_gt_n","T_lt_n","T_eq_n")])))
}
save_comparison(check,"verification/external/68no05.tsv")
