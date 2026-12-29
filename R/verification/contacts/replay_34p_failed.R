# Rscript verification/contacts/replay_34p_failed.R
# Verify both superseded attempts in isolated, in-memory copies.
# Execute only the first version's arithmetic and the later failed
# manifest expression. Replace its writer with a sentinel.
source("verification/contacts/compare.R")
source("shared/measurements.R")
history <- "../investigations/contacts/code/history"
logs <- "../investigations/contacts/logs"
read_source <- function(version) {
    path <- file.path(history,paste0("atac_mask-",version,".py"))
    cat(path,digest::digest(path,file = TRUE,algo = "sha256"),"\n")
    readLines(path)
}
initial <- read_source("initial")
valid <- read_source("valid")
start <- grep("^def calc[(]",initial)
stop <- grep("^def build[(]",initial)
calculation <- initial[start:(stop - 1L)]
stopifnot(!any(grepl("save|open[(]|to_csv|to_parquet|tsv[(]",calculation)))
reticulate::py_run_string(paste(c("import numpy as np",calculation),collapse = "\n"))
old <- reticulate::import_main(convert = FALSE)
tables <- "34_regional/tables"
site <- read_sites("chr19")
pos <- site$pos[site$common]
states <- site$milli[site$common,9:16, ,drop = FALSE]
bits <- readRDS(file.path(tables,"atac_site_membership.rds"))$chr19$kept
results <- list()
for (name in names(bits)) {
    keep <- as.logical(rawToBits(bits[[name]])[seq_along(pos)])
    status <- tryCatch({
        invisible(old$calc(states,old$np$array(pos %/% 25000L),old$np$array(keep),as.integer(max(pos %/% 25000L) + 1L)))
        "success"
    }, error = function(e) {
        cat(conditionMessage(e),"\n")
        if (!grepl("AssertionError",conditionMessage(e))) stop(e)
        "AssertionError"
    })
    results[[name]] <- data.table(attempt = "first", mask = name, status = status)
}
stopifnot(all(vapply(results[1:4],function(z) z$status == "success",TRUE)),
          results$intergenic_far$status == "AssertionError",
          any(grepl("^AssertionError",readLines(file.path(logs,"atac_mask-initial.log")))))
# The second attempt computed all measurements but failed when naming
# the source manifest. The missing name was imported in the final release.
line <- grep("^    file_index[(]",valid)
expr <- sub("^    ","",valid[line + 0:1])
stopifnot(length(expr) == 2L, grepl("RR/",expr[2]), !any(grepl("import.*RR",valid)))
status <- tryCatch({
    reticulate::py_run_string(paste(c("from pathlib import Path","ABCREF = Path('.')","MAR = Path('.')",
        "def file_index(*args): raise RuntimeError('unexpected writer')",expr),collapse = "\n"))
    "success"
}, error = function(e) {
    cat(conditionMessage(e),"\n")
    if (!grepl("NameError: name 'RR' is not defined",conditionMessage(e),fixed = TRUE)) stop(e)
    "NameError"
})
stopifnot(status == "NameError", any(grepl("^NameError: name 'RR' is not defined",
            readLines(file.path(logs,"atac_mask-valid.log")))))
results$second <- data.table(attempt = "second", mask = "manifest", status = status)
print(rbindlist(results))
fwrite(rbindlist(results),"verification/contacts/34p_failed.tsv",sep = "\t")
