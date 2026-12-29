# Rscript verification/external/check_87u0607.R
source("verification/external/limit_compare.R")
ranked <- readRDS(file.path(limit_tables,"decile_members.rds"))
group <- read_npz(file.path(capture,"deciles.npz"))
stopifnot(setequal(names(ranked),names(group)))
x <- load_history("sites")
tests <- list()
for (key in names(ranked)) {
  g <- ranked[[key]]
  stopifnot(all(x$source_index[g$row]==g$source_index))
  tests[[key]] <- compare_tables(g["bin"],data.frame(bin=group[[key]]+1L),key)
}
members <- limits_table("split_samples")
for (name in unique(members$split)) {
  q <- members[members$split==name,]
  if (length(intersect(q$date[q$role=="ranking"],q$date[q$role!="ranking"]))) stop(name)
}
keys <- c("panel","subset","age","ac_hold","mark","zone")
tests$libraries <- check_profile("decile_libraries",c(keys,"sample","bin"))
tests$rank <- check_profile("rank_contrasts",c(keys,"lo","hi"))
tests$fits <- check_profile("curve_fits",keys)
tests$bins <- check_profile("deciles",c(keys,"bin"))
tests$slope <- check_profile("common_slope",c("panel","subset","age","zone"))
tests$interval <- check_profile("rank_library_intervals",c("panel","subset","age","zone","low_bin","high_bin"))
stopifnot(any(grepl("multiple values for keyword argument 'lo'",readLines(file.path(releases,"curves_first.log")),fixed=TRUE)))
cat(sum(vapply(ranked,nrow,1L)),"site assignments,",nrow(members),"date-role labels\n")
save_comparison(do.call(rbind,tests),"verification/external/87u0607.tsv")
