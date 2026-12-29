# Rscript verification/contacts/check_66k3.R
# Original output carries nine significant digits. Allow 5.1e-9
# relative plus 1e-11 absolute for pseudoinverse and BLAS reductions.
# Require exact assignments, coverage, model sizes and interval decisions.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
base <- c("tracks","width","score","subset","selector","level","motif")
checks <- list()
for (name in c("library","contrasts")) {
    file <- paste0("intratile_",name,".tsv.gz")
    key <- c(base,if (name == "library") "track" else c("mark","stage","batch"))
    read <- function(folder) fread(file.path(folder,file),colClasses = c(batch = "character"))
    x <- read(out)
    y <- read(old)
    exact <- setdiff(names(y),c("estimate","lo","hi","perm_p","min_leave_chr","max_leave_chr","jack_se"))
    checks[[file]] <- check_columns(x,y,file,key,tolerance = 1e-11,relative = 5.1e-9,exact = exact)
    if (name == "contrasts") {
        both <- merge(x,y,by = key)
        for (label in c("lo","hi","estimate")) stopifnot(identical(sign(both[[paste0(label,".x")]]),
                                        sign(both[[paste0(label,".y")]])))
        stopifnot(all(round(both$perm_p.x * both$perm_N.x) == round(both$perm_p.y * both$perm_N.y)))
    }
}
write_comparisons(checks,"66k3.tsv")
