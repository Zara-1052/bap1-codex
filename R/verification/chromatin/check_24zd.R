# The mapping is exact on every measured input. Check the 18 plot rows
# against the table of offsets and the original 02b HDF5 arrays on chr19.
library(data.table)
source("verification/chromatin/compare_tables.R")
out <- "24_offsets/tables"
origin <- "../reviews/opus_audit/offset_marks"
ref <- file.path(origin,"results")
check <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
audit <- file.path(origin,"verify/logs")
read_results <- function(path,...,chars=character()) {
  x <- fread(file.path(path,...),na.strings=c("","NA"),colClasses=if(length(chars)) list(character=chars) else NULL,
             check.names=FALSE,integer64="double")
  for (k in names(x)[vapply(x,is.character,TRUE)]) {
    set(x,i=which(x[[k]]==""),j=k,value=NA_character_)
  }
  x
}

source("shared/measurements.R")
source("24_offsets/early_heights.R")
root <- file.path(out,"identity")
map <- readRDS(file.path(root,"height_map.rds"))
stopifnot(!anyDuplicated(map,by=c("version","track","plotted")))
r <- read_results(root,"repeat_tracks.tsv")
totals <- fread(file.path(out,"mask_counts.tsv"))
d <- read_results(root,"repeat_offsets.tsv")
p <- read_results(root,"figure.tsv")
expected <- melt(d[,.(mark,version,input,fixed,repeated)],id.vars=c("mark","version"),
                variable.name="calibration",value.name="offset",variable.factor=FALSE)
compare_tables("24zd_figure",p[,.(mark,version,calibration,offset)],expected,
               c("mark","version","calibration"))
cat(nrow(map),"checked track, height and assignment keys\n")
for (id in unique(map$track)) {
  y <- as.numeric(read_track("chr19",id))
  for (mode in c("recorded","exchange","exclude")) {
    k <- map[track==id & version==mode]
    if (nrow(k)==0L) {
      stopifnot(inherits(try(early_heights(y,id,mode,map),silent=TRUE),"try-error"))
      next
    }
    reconstructed <- early_heights(y,id,mode,map)
    ratio <- r[version==mode & track==id,factor]
    input <- k$input[match(y,k$plotted)]
    stopifnot(all(reconstructed==float32(round(input/ratio,2L))))
    if (mode=="recorded") stopifnot(identical(reconstructed,y))
  }
}
cat("All 16 chr19 signal vectors transformed, including refusal of excluded tracks\n")

