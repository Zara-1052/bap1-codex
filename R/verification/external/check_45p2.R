# Rscript verification/external/check_45p2.R
# The source rounded the weighted pool percentages to 11 digits before
# averaging and subtracting. Keep the corresponding 1e-9 point allowance.
source("verification/core/compare.R")
tables <- "45_acquisition/tables"
ref <- "../investigations/acquisition/results"
checks <- list()
for (tag in c("pools","effects")) {
  file <- paste0("age_figure_",tag,".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  fields <- if (tag=="effects") c("group","mark") else c("stage","genotype","sample","arm")
  checks[[tag]] <- compare_tables(x,y,tag,fields,setdiff(names(y),c(fields,"sex","batch")),atol=1e-9,rtol=5.1e-11)
}
bins <- subset(read_tsv(file.path(ref,"trajectory.tsv.gz")),panel=="range" & unit=="tiles" & other=="")
x <- data.table::fread(file.path(tables,"age_figure_curves.tsv"),colClasses=c(other="character"),na.strings="NA",data.table=FALSE)
y <- subset(bins,measure %in% c("total_P12","total_adult"))
normal <- subset(bins,measure=="total_normal")
y$control_change <- normal$value[match(y$group,normal$group)]
checks$curves <- compare_tables(x[names(y)],y,"curves",c("group","measure"),
                 c("value","lo","hi","min_split","max_split","control_change"),atol=2e-10,rtol=5.1e-10)
save_comparison(do.call(rbind,checks),"verification/external/45p2.tsv")
