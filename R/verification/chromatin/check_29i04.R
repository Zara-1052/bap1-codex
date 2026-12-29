source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_regions/regional_measurements.R")
out <- regional_root
folder <- file.path(retained,"regional")
key <- new("regional_grid.tsv.gz")
file <- file.path(folder,"summary.parquet")
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
header <- pq$ParquetFile(file)
source_names <- unlist(reticulate::py_to_r(header$schema$names))
header$close()
compare_tables("29i04_key",key,as.data.table(read_parquet(file,names(key))),"landmark")
# All measurements must agree in presence and row number. Allow
# 1e-12 absolute error from elementwise logs and arithmetic order.
# Preserve every detected sign change as a separate error.
columns <- names(key)
for (zone in ranges$region) {
  d <- readRDS(file.path(out,"derived",paste0(zone,".rds")))
  columns <- c(columns,names(d))
  y <- as.data.table(read_parquet(file,names(d)))
  stopifnot(identical(names(d),names(y)),nrow(d)==nrow(y),nrow(d)==nrow(key))
  report <- rbindlist(lapply(names(d),function(name) {
    a <- d[[name]]
    b <- y[[name]]
    missing <- xor(is.na(a),is.na(b))
    error <- abs(a-b)
    error[is.na(error)] <- 0
    beyond <- missing | error>1e-12
    signs <- sign(a)!=sign(b)
    i <- which.max(error)
    data.table(field=name,n=length(a),missing=sum(is.na(a)),changed=sum(missing),max_error=max(error),
               beyond=sum(beyond),signs=sum(signs,na.rm=TRUE),example=key$landmark[i],actual=a[i],reference=b[i])
  }))
  write_precise(report,file.path("verification/chromatin/fields",paste0("29i04_",zone,".tsv")))
  print(report[,.(region=zone,values=sum(n),missing=sum(missing),max_error=max(max_error),
                  failed=sum(beyond),signs=sum(signs))])
  if (any(report$beyond>0 | report$signs>0)) {
    print(head(report[beyond>0 | signs>0]))
    stop("Different values for ",zone)
  }
}
stopifnot(identical(source_names,columns))
cat("Every regional source field in order",length(columns),"columns for",nrow(key),"sites\n")

# Repeat both original interval checks against newly regenerated
# measurements. Their reference versions used the earlier full
# central and paired outer definitions from 29f04 and 29b03.
values <- region_data(key,c(public_signals,lab_tracks),c("center","outer"))
late <- readRDS("29_reference/tables/external_me3.rds")
late <- late[match(key$landmark,landmark)]
medians <- reference_vector(key)
for (zone in c("center","outer")) {
  pooled <- pool_tiles(values,zone)
  target <- if (zone=="center") "clean5" else "cleanF"
  suffix <- if (zone=="center") "L" else "flank"
  valid <- pooled$valid
  stopifnot(identical(valid,late[[target]]))
  signal <- relative_chip(pooled,medians)
  for (i in seq_len(nrow(pairs))) {
    expected <- late[[paste(pairs$stage[i],pairs$rep[i],suffix,sep="_")]]
    actual <- signal[,pairs$ip[i]]-signal[,pairs$input_gsm[i]]
    stopifnot(all(abs(actual[valid]-expected[valid])<=1e-5+1e-4*abs(expected[valid])))
  }
}
f <- flank_table(use="all",fields=lab_tracks)
earlier <- f[match(key$landmark,landmark)]
outer <- pool_tiles(values,"outer")
stopifnot(identical(earlier$adequate,outer$valid))
expected <- as.matrix(earlier[outer$valid,..lab_tracks])
actual <- outer$value[outer$valid,lab_tracks]
stopifnot(all(abs(actual-expected)<=1e-5+1e-4*abs(expected)))
cat("All 14 IP pair, all 82 laboratory track and eligibility comparisons repeated\n")
