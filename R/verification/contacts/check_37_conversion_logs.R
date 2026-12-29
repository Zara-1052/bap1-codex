# Rscript verification/contacts/check_37_conversion_logs.R
# Reconcile each zoomify and balancing job with its archived laboratory
# input identity and complete 5 kb pixel comparison. A failed wrapper
# does not establish successful execution. Use the later P13 M1 replay.
source("verification/contacts/compare.R")
registry <- fread("../investigations/contacts/results/map_files.tsv",integer64="double")
ref <- "verification/contacts"
out <- file.path(ref,"rebuilt")
measurements <- fread(file.path(out,"37c_maps.tsv"))
second <- fread(file.path(out,"37_repeat_digests.tsv"))
hash <- function(file) digest::digest(file=file.path(ref,file),algo="sha256")
reader <- hash("regenerate_37_reference.py")
earlier <- hash("iterations/regenerate_37_reference_first.py")
wrapper <- hash("regenerate_37_lab.R")

# The first and second P13 logs distinguish the code present during the
# initial setup from the exact comparator selected when balancing ended.
# The initial program accumulated the same integers in a dense workspace.
# The later comparator sorts nonzero keys and reduces duplicate addresses.
results <- lapply(measurements$id,function(id) {
    run <- if(id=="P13_ctrl_M1") 2L else 1L
    file <- sprintf("logs/contacts/regenerate_37_%s_%d.log",id,run)
    lines <- readLines(file,warn=FALSE)
    only <- function(pattern) {
        text <- grep(pattern,lines,value=TRUE)
        if(length(text)!=1L) stop(file," missing or repeated ",pattern)
        trimws(text)
    }
    first_hash <- sub("^Reference program ","",only("^Reference program "))
    used_hash <- sub("^Reference comparator SHA256 ","",only("^Reference comparator SHA256 "))
    stopifnot(any(lines=="status=0"),any(startsWith(lines,paste0(wrapper,"  "))),
              first_hash %in% c(reader,earlier),used_hash==reader)
    inputs <- grep("^5 kb input ",lines,value=TRUE)
    stopifnot(length(inputs)==3L,uniqueN(inputs)==1L)
    parts <- strsplit(trimws(inputs[1])," +")[[1]]
    record <- strsplit(only("^Every coarsened tuple verified ")," +")[[1]]
    stopifnot(length(parts)==5L,length(record)==7L,parts[4]==record[5])
    it <- grep("Iteration [0-9]+: ",lines,value=TRUE)
    stopifnot(length(it)>0L)
    cycles <- as.integer(sub(":.*$","",sub("^.*Iteration ","",it)))
    stopifnot(identical(cycles,seq_along(cycles)))
    variance <- as.numeric(sub("^.*: ","",tail(it,1)))
    stopifnot(variance<1e-5)
    data.table(id,source=parts[4],sha256=parts[5],repeated=length(inputs),
           pixels=as.numeric(record[6]),total=as.numeric(record[7]),
           iterations=length(it),criterion=variance,log=file,
           before_conversion=first_hash,reader=used_hash)
})
receipts <- rbindlist(results)
stopifnot(nrow(receipts)==12L,all(receipts$reader==reader),
    identical(receipts[before_conversion!=reader,id],"P13_ctrl_M2"),
    second[version=="repeat_run",pixels]==receipts[id=="P13_ctrl_M1",pixels])
source_files <- registry[match(receipts$source,path),.(source=path,sha256)]
checks <- list(
    source=check_columns(receipts,source_files,"source SHA before and after",keys="source"),
    data=check_columns(receipts,measurements,"all sparse keys and counts",keys="id",
                       fields=c("source","pixels","total")))
write_precise(receipts,file.path(out,"37_conversion_logs.tsv"))
write_comparisons(checks,"rebuilt/37_conversions.tsv")
