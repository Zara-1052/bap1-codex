# Rscript verification/contacts/replay_31o_connected.R
# Regenerate both domain releases and the historical population in an
# empty private directory. No old coordinates, counts or stages from
# this R project enter the measurement. Only after fitting every stage
# are the products opened in the published R chapter for comparison.
suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
chapter <- "31_panels"
section <- c("section_31a1_adult_tracks.R","section_31a2_homer_models.R",
    "section_31a3_domain_population.R","section_31b_compartments.R",
    "historical/section_31o2_domain_candidates.R","historical/section_31o3_domain_replay.R",
    "historical/section_31o4_july_labels.R","historical/section_31o5_label_repairs.R",
    "historical/section_31o6_july_target_replacement.R",
    "historical/section_31o7_july_heatmaps.R")
helpers <- c("panel_intervals.R","overlap_measures.R")
project <- getwd()
scratch <- tempfile("reproduce_domains_")
sha <- function(path) digest::digest(file=path,algo="sha256")
dir.create(scratch)
dir.create(file.path(scratch,chapter,"historical"),recursive=TRUE)
files <- c(list.files("shared","[.]R$",full.names=TRUE),file.path(chapter,section),
           file.path(chapter,helpers))
dir.create(file.path(scratch,"shared"))
for(path in files) {
    stopifnot(file.exists(path),file.copy(path,file.path(scratch,path),overwrite=FALSE))
}
run <- function(script) {
    here <- getwd()
    on.exit(setwd(here))
    setwd(scratch)
    cat("Rscript",script,sha(script),"\n")
    status <- system2("Rscript",shQuote(script))
    if(status!=0L) stop("Failed ",script)
}
for(script in file.path(chapter,section)) run(script)
products <- setdiff(list.files(scratch,recursive=TRUE),files)
stopifnot(length(products)>0L,all(startsWith(products,paste0(chapter,"/"))))
wanted <- list.files(file.path(chapter,"historical","reconstructed"),full.names=TRUE)
stopifnot(setequal(products[startsWith(products,"31_panels/historical/reconstructed/")],wanted))
# Cairo adds a new document timestamp. Compare the exact pixels on
# all aligned pages after rendering both PDF versions at 90 dpi.
images <- list()
raster <- function(path,prefix) {
    status <- system2("pdftoppm",c("-png","-r","90",shQuote(path),shQuote(prefix)))
    stopifnot(status==0L)
    pages <- sort(Sys.glob(paste0(prefix,"-*.png")))
    stopifnot(length(pages)>0L)
    vapply(pages,sha,"",USE.NAMES=FALSE)
}
for(path in products[endsWith(products,".pdf")]) {
    name <- basename(path)
    first <- raster(file.path(project,path),file.path(scratch,paste0("before_",name)))
    second <- raster(file.path(scratch,path),file.path(scratch,paste0("after_",name)))
    stopifnot(length(first)==length(second))
    images[[path]] <- data.table(path,page=seq_along(first),first,second,identical_pixels=first==second)
}
pages <- rbindlist(images)
stopifnot(nrow(pages)==18L)
write_precise(pages,"verification/contacts/31o_connected_pages.tsv")
evidence <- rbindlist(lapply(products,function(path) {
    actual <- file.path(project,path)
    repeat_path <- file.path(scratch,path)
    stopifnot(file.exists(actual))
    a <- sha(actual)
    b <- sha(repeat_path)
    same <- a==b
    if(endsWith(path,".pdf")) same <- all(images[[path]]$identical_pixels)
    if(!same && endsWith(path,".gz")) same <- identical(fread(actual),fread(repeat_path))
    if(!same && endsWith(path,".rds")) same <- identical(readRDS(actual),readRDS(repeat_path))
    data.table(path,first=a,connected=b,exact_bytes=a==b,identical_contents=same)
}))
write_precise(evidence,"verification/contacts/31o_with_maps.tsv")
print(evidence[, .N,by=.(exact_bytes,identical_contents)])
if(any(!evidence$identical_contents)) {
    print(evidence[identical_contents==FALSE])
    stop("Investigate mismatched outputs before accepting the replay")
}
cat("Verified",length(products),"products including",length(wanted),"reconstructed domain files\n")
