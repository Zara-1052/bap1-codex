# From research/R in mariner_env with the 02b grids selected via BAP1_BINS
# Rscript verification/rna/check_after_retirement.R
# Check the rebuilt contact, GST and chromatin inputs after source-cache
# retirement. Never follow an old input path inside a historical manifest.
source("65_gst_scale/signal_grid.R")
out <- "verification/rna"
alternate <- file.path(out,"19_order")
primary <- "19_long_genes/tables"
earlier <- file.path(out,"iterations/19d_supplied")
bins_dir <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("GST_WORKERS","1"))
hash <- function(f) digest::digest(file=f,algo="sha256",serialize=FALSE)
inputs <- function(directory) read.delim(file.path(directory,"contact_inputs.tsv"))
old <- inputs(earlier)
stopifnot(nrow(old)==31L)

# 1. Both supported networks now reside in the R tree. Authenticate
# each 37e bin file against its 19d input manifest and its matching
# sample, grid and SHA-256 in the separate 37e metadata.
series <- list(ordinary=inputs(primary),original_order=inputs(alternate))
records <- list()
for (version in names(series)) {
  d <- series[[version]]
  fields <- c("tag","map","step","n_bins")
  stopifnot(identical(old[fields],d[fields]),all(endsWith(d$path,".rds")),
            !anyDuplicated(d$path),all(file.exists(d$path)))
  section <- if (version=="ordinary") "37_nuclear/tables/network/" else "verification/contacts/network_order/"
  stopifnot(all(startsWith(d$path,section)))
  d$version <- version
  d$observed <- vapply(d$path,hash,"",USE.NAMES=FALSE)
  for (i in seq_len(nrow(d))) {
    data <- jsonlite::fromJSON(sub("[.]rds$",".json",d$path[i]))
    if (d$map[i]!=data$details$sample || d$n_bins[i]!=data$details$n ||
        d$step[i]!=data$details$bin_size || d$observed[i]!=data$bins_sha) stop(d$path[i])
  }
  stopifnot(all(d$observed==d$sha256))
  cat(version,nrow(d),"networks match both current records.\n")
  records[[version]] <- d
}
files <- read.delim(file.path(out,"19_order_files.tsv"))
files$hash_alternate <- vapply(file.path(alternate,files$file),hash,"")
files$hash_historical <- vapply(file.path(earlier,files$file),hash,"")
stopifnot(nrow(files)==16L,all(files$hash_alternate==files$current),
          all(files$hash_historical==files$prior),all(files$hash_alternate==files$hash_historical))
cat(nrow(files),"products in alternate and historical order remain byte-identical.\n")

# 2. Check the shared HDF5 grids used for the 19b direct diagnostic,
# 19q2 recalibration and 65gs01 normalized autosomes. The 02b per-file
# record carries the original BigWig hash and completed HDF5 hash.
identity <- read.delim("24_offsets/tables/identity/repeat_tracks.tsv")
gst <- read_scale("grid_inventory.tsv")
used <- c("adult_ub_ctrl_all_1",unique(identity$track[identity$different>0]),
          unique(sub("__rnorm$","",gst$name[gst$source=="02b"])))
tracks <- read.delim("02_chromatin_signals/tables/track_hashes.tsv")
index <- match(unique(used),tracks$track)
stopifnot(!anyNA(index))
proof <- tracks[index,]
proof$grid_md5 <- proof$stored_md5 <- NA_character_
for (i in seq_len(nrow(proof))) {
  id <- proof$track[i]
  record <- readRDS(file.path(bins_dir,paste0(id,".rds")))
  proof$grid_md5[i] <- unname(tools::md5sum(file.path(bins_dir,paste0(id,".h5"))))
  proof$stored_md5[i] <- unname(record$check)
  used_here <- gst$source_sha256[gst$source=="02b" & gst$name==paste0(id,"__rnorm")]
  stopifnot(proof$sha256[i]==unname(record$source),all(used_here==proof$sha256[i]),
            proof$grid_md5[i]==proof$stored_md5[i])
}
cat(nrow(proof),"02b grids, matching HDF5 and source digests.\n")

# 3. Regenerate all 62 × 20 height arrays from the delivered R
# dictionaries. Compare to independent BigWig queries and the 65gs01
# inventory in original little-endian float32 storage order.
independent <- do.call(rbind,lapply(0:2,function(i)
   read.delim(file.path(out,"iterations/gst/original/grids",paste0("heights_",i,".tsv")))))
keys <- function(x) paste(x$name,x$chrom)
stopifnot(nrow(gst)==1240L,!anyDuplicated(keys(gst)),!anyDuplicated(keys(independent)),
          setequal(keys(gst),keys(independent)))
check_height <- function(tag) {
  d <- gst[gst$name==tag,]
  latest <- independent[match(keys(d),keys(independent)),]
  stopifnot(nrow(d)==20L)
  d$reopened <- NA_character_
  for (i in seq_len(nrow(d))) {
    y <- track_values(tag,d$chrom[i])
    stopifnot(length(y)==d$bins[i],sum(y==0)==d$zeros[i])
    d$reopened[i] <- digest::digest(writeBin(y,raw(),size=4L,endian="little"),
                                   serialize=FALSE,algo="sha256")
  }
  d$independent <- latest$sha256
  if (!all(d$reopened==d$height_sha256 & d$reopened==d$independent)) stop(tag)
  cat(tag,"all 20 chromosomes checked\n")
  d[c("name","chrom","source","bins","height_sha256","reopened","independent")]
}
arrays <- parallel::mclapply(unique(gst$name),check_height,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(arrays,is.data.frame,TRUE)))
heights <- do.call(rbind,arrays)
cat(sum(heights$bins),"heights restored from the delivered files.\n")
write_precise(do.call(rbind,records),file.path(out,"current_networks.tsv"))
write_precise(files,file.path(out,"current_network_products.tsv"))
write_precise(proof,file.path(out,"current_bins.tsv"))
write_precise(heights,file.path(out,"current_gst_heights.tsv"))
