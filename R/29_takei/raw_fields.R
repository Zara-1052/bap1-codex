# 29_takei/raw_fields.R
# The surviving archive examples are CSV records from the two original
# probe logs. These functions also accept complete field streams.
source("29_takei/spot_groups.R")
positions_xyz <- c("x_um","y_um","z_um")
raw_columns <- c(identity_fields,"name","chrom","dbscan_ldp_nbr_allele",positions_xyz,markers,position_fields)

# Use the original Arrow decoder for decimal conversion. Every selected
# column and every assignment is specified here in R.
read_raw_csv <- function(lines) {
  arrow <- reticulate::import("pyarrow",convert=FALSE)
  csv <- reticulate::import("pyarrow.csv",convert=FALSE)
  builtins <- reticulate::import_builtins(convert=FALSE)
  text <- paste0(paste(lines,collapse="\n"),"\n")
  bytes <- builtins$str(text)$encode("utf-8")
  types <- setNames(lapply(raw_columns,function(k) {
    if (k %in% identity_fields) return(arrow$int32())
    if (k %in% c("name","chrom")) return(arrow$string())
    arrow$float64()
  }),raw_columns)
  tbl <- csv$read_csv(arrow$BufferReader(bytes),read_options=csv$ReadOptions(use_threads=FALSE),
                    convert_options=csv$ConvertOptions(column_types=types,include_columns=as.list(raw_columns)))
  as.data.table(reticulate::py_to_r(tbl$to_pandas(use_threads=FALSE)))
}

# Match first within a field, then filter the published doublets. A cell
# absent from the roster remains in the initial census. Convert mm10
# locus IDs to zero-based row numbers, recording -1 for a missing bin.
convert_raw_spots <- function(raw,roster,loci,bins) {
  stopifnot(uniqueN(raw$rep)==1L,uniqueN(raw$fov)==1L,!anyNA(raw$cellID),!anyNA(raw$name))
  known <- roster[rep==raw$rep[1L] & fov==raw$fov[1L]]
  stopifnot(nrow(known)>0L,!anyDuplicated(known$cellID))
  i <- match(raw$cellID,known$cellID)
  doublet <- known$doublet[i]
  keep <- which(!is.na(doublet) & doublet==0L)
  selected <- copy(raw[keep])
  selected[,leiden:=known$leiden[i[keep]]]
  selected[,locus_index:=match(name,loci$locus)-1L]
  invalid <- which(is.na(selected$locus_index) | selected$chrom!=loci$chrom[selected$locus_index+1L])
  if (length(invalid)) {
    print(selected[invalid[1L],.(rep,fov,cellID,name,chrom)])
    stop("DNA spot failed the locus crosswalk")
  }
  selected[,bin_number:=match(loci$bin_id[locus_index+1L],bins$bin_id,nomatch=0L)-1L]
  for (key in c(positions_xyz,markers)) set(selected,j=key,value=float32(selected[[key]]))
  retained <- c(identity_fields,"leiden","locus_index","bin_number","dbscan_ldp_nbr_allele",
                positions_xyz,markers,position_fields)
  summary <- data.table(n=nrow(raw),unassigned=sum(is.na(i)),doublet=sum(doublet==1,na.rm=TRUE),
                 kept=length(keep),absent_bin=sum(selected$bin_number<0L),
                 typed=sum(as.character(selected$leiden) %in% names(cell_types)))
  stopifnot(summary$unassigned+summary$doublet+summary$kept==summary$n)
  list(kept=selected[,..retained],census=summary)
}

# Stream a restored source member in blocks. Only the codec and tar
# extraction run outside R. The callback receives original-order rows
# for comparison or storage. This route requires the removed source tar.
stream_field <- function(archive,replicate,field,roster,loci,bins,receive) {
  member <- sprintf("cerebellum_rep%d/cerebellum_rep%d_pos%d.csv",replicate,replicate,field)
  pipe <- pipe(paste("tar -xzOf",shQuote(archive),shQuote(member)),open="r")
  on.exit(close(pipe))
  header <- readLines(pipe,n=1L)
  counters <- list()
  seen <- integer()
  repeat {
    rows <- readLines(pipe,n=50000L)
    if (!length(rows)) break
    raw <- read_raw_csv(c(header,rows))
    stopifnot(all(raw$rep==replicate),all(raw$fov==field))
    seen <- union(seen,raw$cellID)
    block <- convert_raw_spots(raw,roster,loci,bins)
    receive(block$kept)
    counters[[length(counters)+1L]] <- block$census
  }
  stopifnot(length(counters)>0L)
  known <- roster[rep==replicate & fov==field & doublet==0L,cellID]
  list(totals=colSums(rbindlist(counters)),cells_seen=length(seen),absent=setdiff(known,seen))
}

