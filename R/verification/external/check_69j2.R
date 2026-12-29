# Rscript verification/external/check_69j2.R
# Compare all decoded template counts. Require exact equality including
# the byte layout of the NPZ fixture after re-encoding when available.
source("69_strand_index/count_archives.R")
source("shared/geo_records.R")
suppressPackageStartupMessages(library(dplyr))
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
old <- file.path(work,"scratch/tet_reference/packing_test/full/SRR13665300/chr1.npz")
new <- "69_strand_index/recovery/fixture/chr1.npz"
a <- read_npz(new)
b <- read_npz(old)
stopifnot(identical(names(a),names(b)))
fixture <- do.call(rbind,lapply(names(a),function(name) {
  stopifnot(identical(dim(a[[name]]),dim(b[[name]])))
  data.frame(name,cells=length(a[[name]]),changed=sum(a[[name]]!=b[[name]]))
}))
print(fixture)
print(c(old=file_sha(old),new=file_sha(new)))
write_precise(fixture,"verification/external/69j2_fixture.tsv")
stopifnot(all(fixture$changed==0L))

# A small real read stream checks the quality pass without assuming
# these are Purkinje samples. Use compact grids of occupied positions.
# Reconstruct the expected flags by grouping the original columns.
directory <- Sys.getenv("BAP1_STREAM_TEST","verification/external/iterations/69j")
runs <- unique(read.delim("verification/external/69j.tsv")$run)
checks <- list()
for (run in runs) {
  ref <- readRDS(file.path("69_strand_index/probes",paste0(run,".rds")))
  for (chr in sort(unique(ref$chr))) {
    path <- file.path(directory,paste0(run,".quality"),paste0("chr",chr,".ev"))
    z <- decode_events(path,quality=TRUE)
    positions <- sort(unique(z$position))
    passing <- z[z$phred>=20L, ]
    passing$first_pair <- passing$insert>0L & !duplicated(passing[c("position","strand","mate","offset","insert")])
    passing$first_read <- !duplicated(passing[c("position","strand","mate","offset")])
    start <- count_endpoints(passing,positions)
    check_site_counts(passing,positions,start)
    q <- count_quality(z,positions,start)
    stopifnot(sum(q$blocks$size)==nrow(z),sum(q$blocks$sum)==nrow(passing))
    x <- ref[ref$chr==chr & ref$insert>0L, ]
    for (key in names(q$counts)) {
      mode <- substring(key,4L)
      selected <- x[x$mate==as.integer(substr(key,2,2)), ]
      if (startsWith(mode,"late")) selected <- selected[selected$block>=4L, ]
      if (endsWith(mode,"q20")) selected <- selected[selected$phred>=20L, ]
      use <- distinct(selected,position,strand,mate,offset,insert,.keep_all=TRUE)
      expected <- table(factor(2L*match(use$position,positions)-1L+use$strand,seq_len(2L*length(positions))),
                         factor(use$retained,0:1))
      candidate <- q$counts[[key]]
      stopifnot(identical(dim(candidate),dim(expected)),all(candidate==expected))
      checks[[paste(run,chr,key)]] <- data.frame(run,chr,mode=key,events=sum(expected),cells=length(expected))
    }
  }
}
result <- bind_rows(checks)
print(result %>% group_by(mode) %>% summarise(across(c(events,cells),sum)))
write_precise(result,"verification/external/69j2_quality.tsv")
