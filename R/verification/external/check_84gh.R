# Rscript verification/external/check_84gh.R
source("verification/external/compare_84_fits.R")
tests <- fit_tests("four","current")
all_versions <- c("refit","four","current")
tests <- c(tests,result_tests("refits",all_versions,c("variant","rot","fold","group"),c("split","n")),
     result_tests("refit_means",all_versions,c("variant","group"),c("rot","fold")),
     result_tests("refit_differences",all_versions,c("variant","contrast"),c("rot","fold")),
     result_tests("holdout_by_rotation",c("four","current"),c("rot","contrast"),"fold"))
# The first program grouped by a dropped split ID. Recreate its
# missing-key error and verify the one-to-one mapping for the correction.
log <- readLines(file.path(replay,"refit/failure.log"))
stopifnot(any(grepl("KeyError: 'split'",log,fixed=TRUE)))
d <- read_tsv(file.path(audit_tables,"holdout_by_rotation.tsv"))
failure <- tryCatch(d[,c("rot","split","contrast")],error=conditionMessage)
print(failure)
stopifnot(is.character(failure),length(failure)==1L)
r <- read_rotations()
arms <- read_tsv(file.path(audit_tables,"refits.tsv.gz"))
stopifnot(all(r$split[arms$rot+1L]==arms$split),nrow(d)==120L)
save_comparison(do.call(rbind,tests),"verification/external/84gh.tsv")
