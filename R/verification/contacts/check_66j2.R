# Rscript verification/contacts/check_66j2.R
# Float serialization is 10 significant digits in the first table and
# 9 in the other two. Allow a further 1e-13 absolute after subtraction.
# Exact comparison signs, genomic intervals and all pair memberships.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
base <- c("method","signal","context","local","contrast")
records <- lapply(paste0("chr",1:19),function(ch) readRDS(file.path("66_noncg/position",paste0(ch,".rds"))))
observed <- rbindlist(lapply(records,"[[","sums"))
expected <- read_parquet(file.path(old,"position_profiles.parquet"))
checks <- list(check_columns(observed,expected,"every profile total",c("chr","method","comparison","signal",
             "distance","context","local","sign"),tolerance = 1e-8,relative = 1e-12,exact = c("n","mass")))
keys <- list(position_pair_profiles.tsv.gz = c(base,"distance","comparison"),
             position_average.tsv.gz = c(base,"distance"),position_local_difference.tsv = c(base,"measure"))
for (file in names(keys)) {
    key <- keys[[file]]
    read <- function(path) {
        d <- fread(file.path(path,file),colClasses = if ("comparison" %in% key) c(comparison = "character") else NULL)
        setorderv(d,key)
        d
    }
    a <- read(out)
    b <- read(old)
    r <- if ("comparison" %in% key) 5.1e-10 else 5.1e-9
    checks[[file]] <- check_columns(a,b,file,key,tolerance = 1e-13,relative = r,exact = c("n_positive","n_negative"))
    for (field in intersect(names(b),c("est","jack_low","jack_high","min_leave_chr","max_leave_chr"))) {
        stopifnot(all(sign(a[[field]]) == sign(b[[field]])))
    }
}
write_comparisons(checks,"66j2.tsv")
