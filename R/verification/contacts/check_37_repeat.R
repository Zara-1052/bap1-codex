# Rscript verification/contacts/check_37_repeat.R
# Compare two P13 control runs after a wrapper error at the end of the
# first recording. Use the normal TMPDIR and supply BAP1_REPEAT_REFERENCE.
source("verification/contacts/compare.R")
source("verification/contacts/rebuilt_references.R")
source("shared/formats.R")
id <- "P13_ctrl_M1"
earlier <- reference_directory(37)
later <- Sys.getenv("BAP1_REPEAT_REFERENCE",file.path(Sys.getenv("TMPDIR"),"network_repeat"))
stopifnot(dir.exists(later),normalizePath(earlier)!=normalizePath(later))
checks <- list()
read_record <- function(base) {
    record <- jsonlite::fromJSON(file.path(base,"lab25",paste0(id,".json")))
    recorded <- jsonlite::fromJSON(file.path(base,"metadata",paste0(id,".json")))
    grid <- read_npz(file.path(base,"metadata",paste0(id,".npz")))
    path <- file.path(base,"lab25",id)
    stopifnot(record$bins_sha==digest::digest(file=paste0(path,".parquet"),algo="sha256"),
              record$blocks_sha==digest::digest(file=paste0(path,".npz"),algo="sha256"))
    list(receipt=data.table(bins=record$bins_sha,blocks=record$blocks_sha,
              masks=record$key$masks,panels=record$key$panels,scope=record$key$version),
         depth=as.data.table(record$details),observations=as.data.table(recorded),
         positions=data.table(weight=grid$weight,eligible=grid$eligible,chosen=grid$chosen))
}
a <- read_record(earlier)
b <- read_record(later)
checks$receipt <- check_columns(a$receipt,b$receipt,"network digests")
checks$depth <- check_columns(a$depth,b$depth,"all depth fields")
checks$inputs <- check_columns(a$observations,b$observations,"observations",
         fields=setdiff(names(a$observations),"sha256"))
checks$weights <- check_columns(a$positions,b$positions,"all bin weights and masks")
runs <- rbindlist(list(first=cbind(a$observations,a$receipt),
                       repeat_run=cbind(b$observations,b$receipt)),idcol="version")
print(runs[,.(version,total,pixels,bins,blocks)])
write_precise(runs,"verification/contacts/rebuilt/37_repeat_digests.tsv")
write_comparisons(checks,"rebuilt/37_repeat.tsv")
