# Rscript verification/external/check_76ab.R
# Every input flag and member is discrete. Allow 2e-11 in the
# floating early totals for decimal input. Technical fields are
# sums over many windows. Permit 2e-10 + 3e-13 times magnitude
# for accumulation order in means, never for event counts.
source("verification/core/compare.R")
source("shared/precision.R")
source("76_tet_controls/window_weights.R")
source("verification/external/control_memberships.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/76"
historical <- file.path(control_root,"historical")
checks <- list()
for (kind in c("bodies","anchors")) for (flag in c(FALSE,TRUE)) {
  target <- paste0(if (flag) "q_" else "",kind)
  ref <- read_parquet(file.path(replay,paste0(target,".parquet")))
  actual <- if (flag) quality_panels()[[kind]] else read_tsv(file.path(control_tables,paste0(kind,".tsv.gz")))
  checks[[target]] <- compare_tables(actual[names(ref)],ref,paste(target,"in order"))
}
early <- read_parquet(file.path(replay,"early.parquet"))
test <- read_tsv(file.path(control_tables,"early_screen.tsv.gz"))
checks$screen <- compare_tables(test[names(early)],early,"early modification",
                  c("chrom","start","end","group"),c("p0","p7"),2e-11)
checks$members <- compare_support("technical")
for (control in c("WT1","WT2","both")) {
  file <- paste0("technical_",control,"_by_chrom.tsv.gz")
  actual <- read_tsv(file.path(historical,file))
  expected <- read_tsv(file.path(old,file))
  key <- c("mode","group","support","layer","weight","window","chrom")
  fields <- setdiff(names(expected),c(key,"n","elements"))
  for (unit in c("region","site")) {
    numerical <- if (unit=="site") fields[!startsWith(fields,"reads_")] else fields
    label <- paste(control,unit)
    checks[[label]] <- compare_tables(actual[actual$weight==unit,setdiff(names(actual),"control")],
                      expected[expected$weight==unit, ],label,key,numerical,2e-10,3e-13)
  }
}
save_comparison(do.call(rbind,checks),"verification/external/76ab.tsv")
