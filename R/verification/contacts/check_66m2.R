# Rscript verification/contacts/check_66m2.R
# Exact indices, four-zone support and all position-ordered sums.
source("verification/contacts/compare.R")
source("shared/formats.R")
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste0("chr",1:19,collapse = ",")),",",fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
checks <- list()
for (ch in targets) {
    x <- readRDS(file.path("66_noncg/spatial",paste0(ch,".rds")))
    y <- read_npz(file.path("/data2/codex/work/retained/noncg/spatial",paste0(ch,".npz")))
    stopifnot(setequal(names(x),names(y)))
    checks[[ch]] <- rbindlist(lapply(names(y),function(name) {
        a <- x[[name]]
        b <- y[[name]]
        stopifnot(identical(dim(a),dim(b)))
        z <- check_columns(data.table(value = as.vector(a)),data.table(value = as.vector(b)),ch)
        z[,field := name]
    }))
}
write_comparisons(checks,paste0("66m2",tag,".tsv"))
