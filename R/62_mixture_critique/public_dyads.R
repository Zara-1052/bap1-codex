# 62_mixture_critique/public_dyads.R
# Stage P7 and P21 bisulfite-only signals from the preserved UCSC
# responses. Map mm39 dyads to the original mm10 laboratory grid.
age_order <- c("P7","P21")
experiments <- setNames(c("SRX33154112","SRX33154114"),age_order)
hub <- "http://smithlab.usc.edu/trackdata/methylation/hub.txt"
reference_dir <- Sys.getenv("BAP1_MM39_DIR","68_nanopore/reference")
map_dir <- Sys.getenv("BAP1_MAP_DIR","68_nanopore/map")
public_files <- file.path(work,"retained/mixture_critique")

# Each request is shorter than 24 Mb. Use equally sized intervals with
# contiguous boundaries. The two tracks must refer to the same exact base.
query_intervals <- function(chr,size) {
  pieces <- ceiling(size/24000000)
  boundaries <- floor((0:pieces)*(size/pieces))
  boundaries[length(boundaries)] <- size
  chunks <- list()
  for (k in seq_len(pieces)) for (age in age_order) {
    experiment <- unname(experiments[age])
    tracks <- paste0("SRP696030_",experiment,c("_sym","_coverage"))
    lo <- as.integer(boundaries[k])
    hi <- as.integer(boundaries[k+1L])
    url <- paste0("https://api.genome.ucsc.edu/getData/track?hubUrl=",hub,
                  ";genome=mm39;track=",paste(tracks,collapse=","),";chrom=",chr,
                  ";start=",lo,";end=",hi,";jsonOutputArrays=1")
    chunks[[length(chunks)+1L]] <- data.frame(age=age,experiment=experiment,chrom=chr,lo=lo,hi=hi,
      file=paste0(experiment,"_",chr,"_",lo,"_",hi,".json.gz"),url=url)
  }
  do.call(rbind,chunks)
}
read_coordinates <- function(directory,chr,fields) {
  rds <- file.path(directory,paste0(chr,".rds"))
  if (file.exists(rds)) return(readRDS(rds)[fields])
  read_npz(file.path(directory,paste0(chr,".npz")),fields)
}

# Decode the JSON arrays. All coordinate, rounding and read thresholds
# are applied after the records have been returned to R.
count_chunk <- function(query,size,tracks) {
  gzip <- reticulate::import("gzip",convert=FALSE)
  json <- reticulate::import("json",convert=FALSE)
  pd <- reticulate::import("pandas",convert=FALSE)
  file <- file.path(public_files,"ucsc",query$file)
  reader <- gzip$open(file,"rt")
  on.exit(reader$close())
  d <- json$load(reader)
  get <- function(key) reticulate::py_to_r(d[[key]])
  prefix <- paste0("SRP696030_",query$experiment,"_")
  link <- tracks$url[tracks$track==paste0(prefix,"coverage")]
  stopifnot(get("hubUrl")==hub,get("genome")=="mm39",get("trackType")=="bigWig",
            get("bigDataUrl")==link,get("chromSize")==size,get("start")==query$lo,get("end")==query$hi)
  table <- function(key) {
    data <- pd$DataFrame(d[[paste0(prefix,key)]],columns=as.list(c("chrom","start","end","value")))
    reticulate::py_to_r(data)
  }
  m <- table("sym")
  cov <- table("coverage")
  stopifnot(nrow(m)>0L,nrow(m)==nrow(cov),2*nrow(m)==get("itemsReturned"),2*nrow(m)<1e6,
            all(m$chrom==query$chrom),all(cov$chrom==query$chrom),
            all(m$start==cov$start),all(m$end==cov$end),all(m$end==m$start+1L),
            all(diff(m$start)>0),min(m$start)>=query$lo,max(m$end)<=query$hi)
  fraction <- m$value
  n <- cov$value
  stopifnot(all(is.finite(fraction) & fraction>=0 & fraction<=1),
            all(is.finite(n) & n==floor(n) & n>=0),max(n)*5.6e-7<.5)
  # The response rounds positive proportions to six significant digits.
  # At this depth at most one integer count can satisfy the rounding bound.
  product <- n*fraction
  modified <- round(product)
  error <- abs(product-modified)
  failures <- sum(error>n*5.6e-7+1e-7)
  if (failures) stop("Cannot reconstruct ",failures," integer counts in ",query$file)
  qc <- data.frame(query,records=nrow(m),covered=sum(n>0),integer_failures=failures,
    coverage_min=min(n),coverage_max=max(n),mean_coverage=mean(n),mean_met=mean(fraction[n>0]),
    largest_discrepancy=max(error),bytes=file.size(file),sha256=sha(file))
  list(pos=m$start,modified=as.integer(modified),depth=as.integer(n),qc=qc)
}

# An exact match requires one target index per mapped laboratory dyad.
# Retain the lift orientation. Each Methbase row already describes both strands.
map_ages <- function(chr,size,sites,tracks,folder) {
  genomic <- read_coordinates(reference_dir,chr,"cg")$cg
  lift <- read_coordinates(map_dir,chr,c("pos10","pos39","strand"))
  ok <- lift$strand!=0
  index <- match(lift$pos39[ok],genomic)
  stopifnot(length(genomic)==sites,all((lift$strand==0)==(lift$pos39<0)),
            !anyNA(index),!anyDuplicated(index),all(genomic[index]==lift$pos39[ok]))
  query <- query_intervals(chr,size)
  counts <- array(0L,c(length(ok),2L,2L),dimnames=list(NULL,age_order,c("modified","depth")))
  reports <- quality <- list()
  for (age in age_order) {
    chunks <- query[query$age==age,]
    pieces <- lapply(seq_len(nrow(chunks)),function(i) count_chunk(chunks[i,],size,tracks))
    collect <- function(key) unlist(lapply(pieces,"[[",key),use.names=FALSE)
    pos <- collect("pos")
    m <- collect("modified")
    n <- collect("depth")
    stopifnot(length(pos)==length(genomic),all(pos==genomic),all(m>=0 & m<=n))
    counts[ok,age,] <- cbind(m[index],n[index])
    reports[[age]] <- data.frame(chrom=chr,age=age,experiment=experiments[age],
      autosomal_dyads=length(pos),nonzero=sum(n>0),all_calls=sum(n),modified=sum(m),n_lab=length(ok),
      n_mapped=sum(ok),n_inverted=sum(lift$strand<0),mapped_observed=sum(n[index]>0),
      mapped_five=sum(n[index]>=5),mapped_ten=sum(n[index]>=10),row.names=NULL)
    quality[[age]] <- do.call(rbind,lapply(pieces,"[[","qc"))
    cat(chr,age,length(pos),"positions,",sum(n[index]>=5),"mapped with 5+ calls\n")
  }
  file <- file.path(folder,paste0(chr,".rds"))
  saveRDS(c(lift,list(counts=counts,ages=age_order)),file)
  stored <- readRDS(file)
  stopifnot(identical(stored$counts,counts),all(stored$counts[!ok,,]==0L))
  list(counts=do.call(rbind,reports),sources=do.call(rbind,quality),
       files=data.frame(chrom=chr,file=file,source_files=nrow(query),bytes=file.size(file),sha256=sha(file)))
}
