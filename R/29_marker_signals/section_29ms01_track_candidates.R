# 29_marker_signals/section_29ms01_track_candidates.R
# Which H3K27me1 preparation best matches each generic laboratory track?
# Unit    one candidate library and 1,000 native 50 bp bins on each of five held chromosomes
# Inputs  29a6 primary correlations, 29c12 H3K27me1 libraries, 02b HDF5 and source BigWigs
# Outputs 29_marker_signals/tables/ me1_proxy_candidates, track checks and input hashes
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms01_track_candidates.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/proxy_tracks.R")
out <- marker_root
dir.create(out,showWarnings=FALSE,recursive=TRUE)
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
meta <- fread("29_coding/tables/coding_me1_libraries.tsv")
mapping <- fread("29_polycomb/tables/bam/fragment_identity.tsv")[assay=="me1"]
tracks <- proxy_key()
pybw <- reticulate::import("pyBigWig",convert=FALSE)
hashes <- fingerprint(meta$path)
stopifnot(all(hashes==meta$sha256))

# 29ms01.1  Nominate a library from the broad summit profile ----
# A high rank correlation alone is insufficient because the same
# mark can share many locations between animals. Check exact track
# provenance here and library-exclusive support next.
records <- probes <- list()
for (i in seq_len(nrow(tracks))) {
  id <- tracks$track[i]
  condition <- tracks$condition[i]
  choices <- mapping[track==id][order(-rho)]
  sample <- meta[match(choices$key[1L],key)]
  stopifnot(nrow(choices)==8L,sample$key==candidates[[condition]],sample$condition==condition)
  path <- tracks$path[i]
  provenance <- readRDS(file.path(bins,paste0(id,".rds")))
  stopifnot(provenance$source==fingerprint(path))
  records[[id]] <- data.table(track=id,path=path,nomination=sample$key,age=sample$age,
        collection=sample$collection,assigned_rep=sample$rep,existing_rho=choices$rho[1L],
        next_rho=choices$rho[2L],sha256=provenance$source)

  # 29ms01.2  Resolve the central 50 kb against the original track ----
  # Compare exact BigWig means over intervals of 50 bp. Include every
  # probed bin when checking the stored plotting grid.
  track <- pybw$open(path)
  for (chr in heldout) {
    grid <- read_track(chr,id,bins)
    left <- as.integer(bp[[chr]]%/%100L*50L)
    raw <- unlist(reticulate::py_to_r(track$stats(chr,left,left+50000L,nBins=1000L,
                                                  exact=TRUE,type="mean")))
    value <- grid[left%/%50L+1:1000]
    stopifnot(length(raw)==1000L,all(abs(value-raw)<=1e-6+1e-7*abs(raw)))
    probes[[paste(id,chr)]] <- data.table(track=id,chrom=chr,start=left+50L*0:999,raw=raw,grid=value)
  }
  track$close()
}
nominations <- rbindlist(records)
print(nominations[,.(track,nomination,assigned_rep,age,collection,existing_rho,next_rho)])
write_precise(nominations[,!"sha256"],file.path(out,"me1_proxy_candidates.tsv"))
write_precise(nominations[,.(track,path,sha256)],file.path(out,"me1_proxy_sources.tsv"))
write_precise(rbindlist(probes),file.path(out,"me1_proxy_probes.tsv.gz"))
cat("Saved both nominations and 10,000 direct checks in",out,"\n")
