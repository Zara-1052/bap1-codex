# Rscript verification/contacts/check_92o_paths.R
# Compare the observed section hashes across both coordinate versions.
source("verification/contacts/compare.R")
p <- "verification/contacts"
catalog <- fread(file.path(p,"92o_path_updates.tsv"))
hash <- function(path) digest::digest(file=path,algo="sha256")
rows <- rbindlist(lapply(seq_len(nrow(catalog)),function(i) {
    file <- catalog$script[i]
    id <- sub("^section_([[:alnum:]]+)_.*","\\1",basename(file))
    before <- file.path(p,"92o_original_scripts",basename(file))
    stopifnot(hash(file)==catalog$updated_sha256[i],hash(before)==catalog$earlier_sha256[i])
    rbindlist(lapply(c("asread","overlay"),function(tag) {
        logs <- list.files("logs/contacts",paste0("^",id,"_",tag,"[0-9]+[.]log$"),full.names=TRUE)
        test <- vapply(logs,function(f) {
            text <- readLines(f,warn=FALSE)
            any(startsWith(text,paste0(catalog$updated_sha256[i],"  "))) &&
              any(text=="status=0") &&
              any(grepl(paste0("Rscript ",file),text,fixed=TRUE)) &&
              (any(grepl("BAP1_PEAK_START=workbook",text,fixed=TRUE))==(tag=="overlay"))
        },logical(1))
        if (!any(test)) stop("No success record for ",tag," ",file)
        data.table(section=id,version=tag,script=file,logged_in=tail(logs[test],1),
                    sha256=catalog$updated_sha256[i])
    }))
}))
write_precise(rows,file.path(p,"92o_paths.tsv"))
cat("All checked",nrow(rows),"command records match their sources under both path settings\n")
