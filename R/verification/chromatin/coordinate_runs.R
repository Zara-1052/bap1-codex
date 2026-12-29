# verification/chromatin/coordinate_runs.R
# Read launch receipts for the coordinate comparison. The resulting
# table records how the work was partitioned and never executes it.
# Working directory research/R. Rscript verification/chromatin/coordinate_runs.R
library(data.table)
setDTthreads(1L)
folder <- "logs/chromatin"
files <- list.files(folder,"^(workbook_|23co|check_23co).*[.]log$",full.names=TRUE)
files <- files[!grepl("[.]interruption[.]",files)]
receipts <- lapply(files,function(file) {
  lines <- readLines(file,warn=FALSE)
  first <- lines[2L]
  launch <- strsplit(first,"Rscript ",fixed=TRUE)[[1L]]
  if (length(launch)!=2L || !file.exists(launch[2L])) stop("Invalid command in ",file)
  variables <- trimws(gsub(" +"," ",gsub("export |;","",launch[1L])))
  # Keep the original machine location in the log. A reader can place
  # the regenerated coverage anywhere using the documented variable.
  variables <- gsub('BAP1_SCALE_BINS=[^ ]+','BAP1_SCALE_BINS="$BAP1_SCALE_BINS"',variables)
  status <- grep("^status=",lines,value=TRUE)
  if (length(status)!=1L) {
    if (!grepl("workbook_24ny_.*[.]1[.]log$",file)) stop("Missing return status in ",file)
    status <- "interrupted group (143)"
  }
  command <- trimws(paste(variables,"Rscript",launch[2L]))
  data.table(start_utc=lines[1L],script=launch[2L],command,log=file,status=sub("^status=","",status))
})
record <- rbindlist(receipts)
print(record[,.N,by=status])
fwrite(record,"verification/chromatin/23co_runs.tsv",sep="\t")
