# Rscript verification/contacts/record_36_runs.R
# Collect the actual completed commands and status codes without
# re-executing a scientific section. Earlier failures stay visible.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
root <- "36_architecture"
logs <- list.files("logs/contacts", "^((check|compare)_)?36.*[.]log$", full.names = TRUE)
rows <- rbindlist(lapply(logs, function(file) {
    text <- readLines(file, warn = FALSE)
    if (length(text) < 4L || !grepl("Rscript ",text[3L])) return(NULL)
    script <- sub("^.*Rscript ","",text[3L])
    digest <- sub(" .*","",text[4L])
    status <- grep("^status=",text,value=TRUE)
    stopifnot(length(status) == 1L)
    current <- digest::digest(file = script, algo = "sha256")
    data.table(start = text[1L], command = trimws(text[3L]), script, log = file,
        status = as.integer(sub("^status=","",status)), sha256 = digest, current_script = current == digest)
}))
files <- list.files(root,"^section_36.*[.]R$", full.names = TRUE)
missing <- setdiff(files,rows[current_script & status == 0L,script])
if (length(missing)) { print(missing); stop("No complete run of a current chapter script") }
fwrite(rows[order(script, log)], "verification/contacts/36_runs.tsv", sep = "\t")
cat(length(files), "current sections all ran, along with", nrow(rows) - length(files),
    "other attempts and comparison commands\n")
print(rows[status != 0L, .(log, status)])
