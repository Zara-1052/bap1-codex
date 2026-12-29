# Rscript verification/contacts/check_66o2.R
# Require the same complete forecast in every arm to 1e-12 absolute
# and use the printed nine-digit summary precision plus 1e-11 absolute.
source("verification/contacts/compare.R")
source("shared/formats.R")
modes <- strsplit(Sys.getenv("NONCG_TRAINING","all,other"),",",fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
checks <- list()
for (mode in modes) {
    name <- paste0("calibration_",mode)
    x <- readRDS(file.path("66_noncg/predictions",paste0(name,".rds")))
    y <- read_npz(file.path("/data2/codex/work/retained/noncg/spatial",paste0(name,".npz")))
    stopifnot(all(x$row == y$row),setequal(names(x$forecasts),setdiff(names(y),"row")))
    for (label in names(x$forecasts)) {
        a <- x$forecasts[[label]]
        b <- y[[label]]
        stopifnot(identical(dim(b),c(nrow(a),2L,2L)))
        table <- as.data.table(cbind(b[,1,1],b[,1,2],b[,2,1],b[,2,2]))
        setnames(table,colnames(a))
        key <- paste(mode,label)
        checks[[key]] <- check_columns(as.data.table(a),table,key,tolerance = 1e-12)
    }
    file <- paste0(name,".tsv")
    checks[[file]] <- check_columns(fread(file.path("66_noncg/tables",file)),
                fread(file.path("../investigations/noncg/results",file)),file,c("training","model","group","subset"),
                tolerance = 1e-11,relative = 5.1e-9,exact = c("n","clipped_overall"))
}
write_comparisons(checks,paste0("66o2",tag,".tsv"))
