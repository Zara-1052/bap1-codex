# Rscript verification/contacts/check_37c.R from research/R
# After regenerate_37_lab.R for each laboratory sample. Check the complete
# pixel counts and all normalized weights against chapter 37. Every raw
# 5 kb to 25 kb tuple has also been compared inside each reference replay.
source("verification/contacts/compare.R")
source("verification/contacts/rebuilt_references.R")
source("shared/formats.R")
tables <- "37_nuclear/tables"
ref <- "../investigations/nuclear/results"
private <- reference_directory(37)
metadata <- file.path(private,"metadata")
grid <- readRDS(file.path(tables,"lab25_grid.rds"))
registry <- fread(file.path(tables,"lab25.tsv"))
registry[, id:=paste(age,sample,sep="_")]
ids <- grid$sources$sample
chosen <- Sys.getenv("HIC_NUCLEAR_SAMPLES","")
if(nzchar(chosen)) ids <- strsplit(chosen,",",fixed=TRUE)[[1]]
stopifnot(all(ids %in% registry$id),!anyDuplicated(ids))
checks <- reports <- list()
intersection <- rep(TRUE,nrow(grid$bins))

# Reconstruct the union of exclusions. The supplied intersection used
# to process a map alone is checked against the joint 12-map decision.
for(id in ids) {
    derived <- read_npz(file.path(metadata,paste0(id,".npz")))
    one <- grid$scaled[,id] & grid$clean & grid$full
    checks[[id]] <- check_columns(
        data.table(weight=grid$weights[,id],eligible=one,chosen=grid$chosen[,id]),
        data.table(weight=derived$weight,eligible=derived$eligible,chosen=derived$chosen),
        id,relative=1e-10,exact=c("eligible","chosen"))
    intersection <- intersection & derived$eligible
    report <- as.data.table(jsonlite::fromJSON(file.path(metadata,paste0(id,".json"))))
    stopifnot(report$id==id)
    reports[[id]] <- report
}
if(setequal(ids,registry$id)) {
    mismatch <- which(intersection != grid$common)
    if(length(mismatch)) print(grid$bins[mismatch[1]])
    stopifnot(!length(mismatch))
    cat(sum(intersection),"bins pass the independently rebuilt common mask\n")
}
results <- rbindlist(reports,fill=TRUE)
keys <- c("age","sample")
cols <- c("source","source_bytes","pixels","total")
checks$inputs <- check_columns(registry[id %in% ids],results,"source, totals and raw tuples",
                                keys=keys,fields=cols,exact=cols)
if(any(results$age=="adult")) {
    original <- fread(file.path(tables,"independent_25kb.tsv"))
    adult <- results[age=="adult"]
    checks$adult <- check_columns(original[sample %in% adult$sample],adult,
       "independent adult observations",keys=keys,
       fields=c("agree_pixels","common_bins","centered_abs_p99"),tolerance=1e-14,
       exact=c("agree_pixels","common_bins"))
}
# Check the pilot, complete and sample-specific results against these
# same inputs. HDF5 timestamps change on regeneration, so compare the
# quantities in the files and retain each new SHA separately.
if(setequal(ids,registry$id)) {
    for (file in list.files(ref,"^lab25.*[.]tsv$")) {
        old <- fread(file.path(ref,file))
        if (!"agree_pixels" %in% names(old)) next
        checks[[file]] <- check_columns(results[old,on=keys,nomatch=NULL],old,file,keys=keys,
           fields=c("source","source_bytes","total","agree_pixels","common_bins","centered_abs_p99"),
           exact=c("source_bytes","total","agree_pixels","common_bins"),tolerance=1e-14)
    }
}
tag <- if(nzchar(chosen)) paste0("_",ids[1]) else ""
print(results[,.(pixels=sum(as.numeric(pixels)),pairs=sum(as.numeric(total))),by=age])
write_precise(results,paste0("verification/contacts/rebuilt/37c_maps",tag,".tsv"))
write_comparisons(checks,paste0("rebuilt/37c",tag,".tsv"))
