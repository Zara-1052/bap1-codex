# Rscript verification/contacts/check_rebuilt.R after chapters 32, 35 and
# 38 have been checked against the new native references. Do the field
# comparisons give the same discrepancies as before retirement?
source("verification/contacts/compare.R")
root <- "verification/contacts"
renewed <- file.path(root,"rebuilt")
panels <- c("P13_ice_ctrl","P13_ice_mut","adult_ice_ctrl","adult_ice_mut","P13_raw_ctrl")
profiles <- c("P13","adult")
combined <- list("35a"=profiles,"35a_cells"=profiles,"35a_probes"=profiles,
                 "35b"=panels,"35c"=panels,"35d2"=panels)
labels <- c("32b_pixels","32b_map_depth","32i_values","32i_expectation",
    names(combined),"35g",paste0("35_forecasts_",c(panels,"histone")),
    "35_inputs","35_inventory","35_retained","35_stages","38a_genic","38g12_rankings")
# Preserve the count of missing cells. The earliest writer printed blank
# row IDs and later wrote NA for records without a numerical difference.
read_report <- function(path) {
    x <- fread(path,integer64="double")
    if("row" %in% names(x)) x[,row:=as.integer(row)]
    x
}
checks <- list()
for(label in labels) {
    extension <- if(label=="35a_probes") ".tsv.gz" else ".tsv"
    earlier <- if(label %in% names(combined)) paste0(label,"_",combined[[label]]) else label
    old_paths <- file.path(root,paste0(earlier,extension))
    current_path <- file.path(renewed,paste0(label,extension))
    first <- rbindlist(lapply(old_paths,read_report))
    next_run <- read_report(current_path)
    stopifnot(identical(names(first),names(next_run)))
    checks[[label]] <- check_columns(next_run,first,label)
}
write_comparisons(checks,"rebuilt/independent_checks.tsv")

# Identify the number of values verified independently in each layer.
raw <- read_report(file.path(renewed,"32b_pixels.tsv"))
promoters <- read_report(file.path(renewed,"32i_values.tsv"))
coarse <- read_report(file.path(renewed,"35a_cells.tsv"))
mirrors <- read_report(file.path(renewed,"35b.tsv"))[stage %in% panels]
genic <- read_report(file.path(renewed,"38a_genic.tsv"))[startsWith(stage,"genic ")]
counts <- data.table(stage=c("5 kb","promoter","25 kb","partners","genic"),
    cells=c(sum(as.numeric(raw$pixels)),sum(promoters$entries),sum(coarse$cells),
            sum(mirrors$n),sum(genic$n)),
    mismatches=c(sum(raw$mismatch),sum(promoters$unequal+promoters$different_missing),
                 sum(coarse$different),sum(mirrors$failures),sum(genic$failures)))
print(counts)
stopifnot(!any(counts$mismatches))
write_precise(counts,file.path(renewed,"comparison_sizes.tsv"))
print(read_report(file.path(renewed,"35_origins.tsv"))[, .N,by=source])
