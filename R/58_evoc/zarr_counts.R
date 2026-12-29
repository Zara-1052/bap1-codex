# 58_evoc/zarr_counts.R
# The codec reads a Zarr v2 array. R supplies the block bounds, aligns
# the two strand coordinates and assigns fields to the requested samples.
# Open in a separate R process if the standard Python decoder is loaded.
Sys.setenv(RETICULATE_PYTHON=Sys.getenv("BAP1_ZARR_PYTHON",
    file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/evoc_strands/bin/python")))
source("58_evoc/strand_values.R")
zarr <- reticulate::import("zarr",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
builtin <- reticulate::import_builtins(convert=FALSE)
from_py <- reticulate::py_to_r
stopifnot(startsWith(from_py(zarr$`__version__`),"2."))
# A half-open row slice in the source file, including all its sample columns.
store_rows <- function(a,name,start=0L,end=NULL) {
  x <- a[[name]]
  array_from_file(x$`__getitem__`(builtin$slice(as.integer(start),if (is.null(end)) NULL else as.integer(end))))
}
store_description <- function(a) {
  shape <- function(name) unlist(from_py(a[[name]]$shape),use.names=FALSE)
  kind <- function(name) from_py(a[[name]]$dtype$kind)
  n <- shape("ref_position")
  samples <- store_rows(a,"sample_id")
  attrs <- from_py(a$attrs$asdict())
  stopifnot(length(n)==1L,n>0,length(samples)>0,!anyDuplicated(samples),
    attrs$context=="CG",attrs$coordinate_basis %in% 0:1)
  for (k in c("strand","contig","ref_position")) stopifnot(identical(shape(k),n))
  for (k in c("sample_id","contig","strand")) stopifnot(kind(k) %in% c("S","U"))
  for (k in evoc_fields) {
    if (!all(shape(k)==c(n,length(samples))) || !kind(k) %in% c("u","i"))
      stop("Expected a count matrix in ",k)
  }
  list(n=n,samples=samples,basis=attrs$coordinate_basis,context=attrs$context,reference=attrs$ref_name,
       chunks=unlist(from_py(a[["num_modc"]]$chunks)),dtype=from_py(builtin$str(a[["num_modc"]]$dtype)))
}
list_source <- function(path,samples=NULL) {
  if (!file.exists(path)) stop("Missing ",path)
  store <- zarr$ZipStore(path,mode="r")
  on.exit(store$close())
  hdr <- store_description(zarr$open_group(store=store,mode="r")[["arrays"]])
  if (!is.null(samples) && !setequal(hdr$samples,samples)) stop("Sample set differs for ",path)
  hdr
}
# A selected zero count is different from a missing observation. A strand
# slot must be filled exactly once, even across two consecutive blocks.
scan_strands <- function(path,panel,samples,header,block=NULL) {
  info <- file.info(path)[c("size","mtime")]
  store <- zarr$ZipStore(path,mode="r")
  on.exit(store$close())
  a <- zarr$open_group(store=store,mode="r")[["arrays"]]
  stopifnot(identical(store_description(a),header),setequal(samples,header$samples),
            length(samples)==length(header$samples))
  columns <- match(samples,header$samples)
  query <- split(seq_len(nrow(panel)),sub("^chr","",panel$chrom))
  for (i in query) stopifnot(all(diff(panel$pos0[i])>=2L))
  if (is.null(block)) block <- min(max(4096L,header$chunks[1]),500000L)
  n <- nrow(panel)
  seen <- logical(2L*n)
  counts <- array(0,c(2L*n,length(samples),5L))
  for (start in seq.int(0L,header$n-1L,by=block)) {
    end <- min(start+block,header$n)
    chrom <- sub("^chr","",store_rows(a,"contig",start,end))
    strand <- store_rows(a,"strand",start,end)
    pos <- as.numeric(store_rows(a,"ref_position",start,end))-header$basis
    take <- slots <- integer()
    for (chr in intersect(unique(chrom),names(query))) {
      i <- which(chrom==chr)
      if (any(!strand[i] %in% c("+","-"))) stop("No strand on ",chr)
      minus <- strand[i]=="-"
      # The complementary cytosine lies opposite the adjacent plus G.
      # Map it back one base, then retain the strand as a separate index.
      forward <- pos[i]-minus
      at <- query[[chr]]
      j <- at[match(forward,panel$pos0[at])]
      found <- which(!is.na(j))
      take <- c(take,i[found])
      slots <- c(slots,2L*j[found]-1L+minus[found])
    }
    if (!length(slots)) next
    repeated <- which(seen[slots] | duplicated(slots))
    if (length(repeated)) stop("Repeated strand at input row ",start+take[repeated[1]])
    for (k in seq_along(evoc_fields)) {
      field <- store_rows(a,evoc_fields[k],start,end)
      x <- field[take,columns,drop=FALSE]
      if (anyNA(x) || min(x)<0 || max(x)>=2^32) stop("Count out of range in ",evoc_fields[k])
      counts[slots, ,k] <- x
    }
    seen[slots] <- TRUE
  }
  if (!all(seen)) stop(sum(!seen)," missing target strands, first slot ",which(!seen)[1])
  stopifnot(identical(info,file.info(path)[c("size","mtime")]))
  dim(counts) <- c(2L,n,length(samples),5L)
  z <- aperm(counts,c(2L,1L,3L,4L))
  dimnames(z) <- list(NULL,c("plus","minus"),samples,evoc_fields)
  stopifnot(all(z[, , ,1]+z[, , ,2]<=z[, , ,3]),all(z[, , ,3]+z[, , ,4]<=z[, , ,5]))
  z
}

# Convert one complete study to one binary ZIP member per sample.
# The diagnostic digest tests the sum across strands, never each side alone.
encode_library <- function(x,id,expected) {
  collapse <- x[,1, ]+x[,2, ]
  stopifnot(max(collapse)<2^32)
  encode <- function(y,type) np$array(y,dtype=type)$tobytes(order="C")
  sha <- function(bytes) from_py(reticulate::import("hashlib",convert=FALSE)$sha256(bytes)$hexdigest())
  merged <- sha(encode(collapse,"<u4"))
  dtype <- if (max(x)<65536) "<u2" else "<u4"
  raw <- encode(x,dtype)
  paired <- rowSums(x[, ,3]+x[, ,4]>0)==2L
  list(record=list(sample=id,max_count=max(x),paired=sum(paired),dtype=dtype,sha256=sha(raw),
     merged_sha256=merged,match=merged==expected),raw=raw)
}
write_strands <- function(inputs,spec,panel,output) {
  part <- paste0(output,".part")
  if (file.exists(output) || file.exists(part)) stop("Choose a fresh destination ",output)
  stopifnot(nrow(panel)==spec$targets,identical(unlist(spec$fields),evoc_fields))
  zip <- reticulate::import("zipfile",convert=FALSE)
  archive <- zip$ZipFile(part,"x",compression=zip$ZIP_DEFLATED,compresslevel=4L)
  on.exit(archive$close())
  datasets <- list()
  for (request in spec$datasets) {
    stage <- request$stage
    if (!stage %in% names(inputs)) next
    path <- inputs[[stage]]
    ids <- unlist(request$samples)
    header <- list_source(path,ids)
    counts <- scan_strands(path,panel,ids,header)
    records <- list()
    for (j in seq_along(ids)) {
      out <- encode_library(counts[, ,j, ],ids[j],request$expected[[j]])
      archive$writestr(paste0(ids[j],".bin"),out$raw)
      records[[j]] <- out$record
      cat(stage,ids[j],out$record$paired,"paired, merged counts agree",out$record$match,"\n")
    }
    file <- reticulate::import("os",convert=FALSE)$stat(path)
    datasets[[length(datasets)+1L]] <- list(stage=stage,source=path,source_bytes=file.size(path),
       source_mtime_ns=from_py(builtin$str(file$st_mtime_ns)),header=header,records=records)
  }
  stopifnot(length(datasets)>0)
  report <- list(panel=spec$panel,fields=evoc_fields,targets=nrow(panel),
      script=digest::digest(file="58_evoc/zarr_counts.R",algo="sha256"),
      layout="site, strand (+ then -), field, C order",
      zarr=from_py(zarr$`__version__`),numpy=from_py(np$`__version__`),datasets=datasets)
  archive$writestr("manifest.json",as.character(jsonlite::toJSON(report,auto_unbox=TRUE,pretty=TRUE,digits=NA)))
  archive$close()
  readback <- zip$ZipFile(part,"r")
  bad <- from_py(readback$testzip())
  readback$close()
  stopifnot(is.null(bad),!file.exists(output),file.rename(part,output))
  for (data in datasets) for (item in data$records) if (!item$match)
    stop(item$sample," differs from prior merged counts. Check ",output)
  invisible(report)
}
