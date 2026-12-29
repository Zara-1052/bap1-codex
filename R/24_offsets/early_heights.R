# 24_offsets/early_heights.R
# Change library heights BEFORE averaging any coordinates. For these
# sixteen files alone, each recorded float32 height has a unique input
# and a unique transformed value under each retained assignment.
# Pass a numeric 50 bp vector from read_track() and its immutable ID.
# Use only with native heights. Excluded IDs or absent mappings stop the call.
early_heights <- function(y,track_id,version,height_map=readRDS("24_offsets/tables/identity/height_map.rds")) {
  stopifnot(length(track_id)==1L,length(version)==1L,
            version %in% c("recorded","exchange","exclude"),is.numeric(y))
  take <- height_map$track==track_id & height_map$version==version
  if (!any(take)) stop("No included early track ",track_id," in ",version)
  from <- height_map$plotted[take]
  to <- height_map$repeated[take]
  stopifnot(!anyDuplicated(from))
  i <- match(y,from)
  if (anyNA(i)) {
    first <- which(is.na(i))[1L]
    stop("Unrecognized original height ",y[first]," at position ",first," in ",track_id)
  }
  to[i]
}

