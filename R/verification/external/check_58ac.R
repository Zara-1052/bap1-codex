# Rscript verification/external/check_58ac.R
# Every count, identifier, missing fraction and binary percentage exact.
source("verification/core/compare.R")
source("58_evoc/strand_values.R")
old <- "../investigations/evoc_strands"
replay <- "verification/external/iterations/58"
digest_file <- function(file) digest::digest(file=file,algo="sha256")
read_record <- function(file) jsonlite::read_json(file,bigint_as_char=TRUE)
spec <- read_record(file.path(evoc_request,"spec.json"))
stopifnot(identical(spec,read_record(file.path(old,"extract/spec.json"))),
  digest_file(file.path(old,"extract/spec.json"))=="901aaf7980bf1bde8951a3c577db8938a5177fae66ab602fec4d265d2bc50bec",
  digest_file(file.path(old,"input/evoc_strands.zip"))=="b113e161a59f2407d977e097e885c60fc74efca8ce2b2aa3b5656a2a1fcc949d",
  digest_file(file.path(old,"extract/sites.tsv.gz"))==spec$panel,
  digest_file(file.path(evoc_request,"sites.tsv.gz"))==spec$panel)
manifest <- read_record(file.path(evoc_tables,"release_manifest.json"))
stopifnot(identical(manifest,read_record(file.path(old,"results/export_manifest.json"))),
          manifest$script==digest_file(file.path(old,"extract/evoc_panel.py")))
sources <- read_tsv(file.path(evoc_request,"sources.tsv"))
log <- readLines("../logs/evoc_panel_inputs.log")
stopifnot(all(vapply(sources$sha256,function(s) any(grepl(s,log,fixed=TRUE)),TRUE)))
libraries <- read_tsv(file.path(evoc_tables,"libraries.tsv"))
prior <- read_tsv(file.path(old,"results/libraries.tsv"))
prior$match <- as.logical(prior$match)
tests <- list(libraries=compare_tables(libraries,prior,"libraries","sample"))
# Same ordered byte streams on each interface. Missing values are encoded
# as -1 in both languages and counted separately.
sha <- function(x,size=4L) {
  z <- as.vector(aperm(x,rev(seq_along(dim(x)))))
  z <- if (size==4L) as.integer(z) else as.double(z)
  digest::digest(writeBin(z,raw(),size=size,endian="little"),algo="sha256",serialize=FALSE)
}
z <- evoc_arrays()
v <- strand_values(z)
sums <- readRDS(file.path(evoc_request,"merged.rds"))
rows <- lapply(seq_len(nrow(libraries)),function(j) {
  p <- simplify2array(lapply(v$percent,function(x) x[, ,j]))
  na <- sum(is.na(p))
  p[is.na(p)] <- -1
  data.frame(id=libraries$sample[j],merged=sha(sums[,j, ]),counts=sha(z[, , ,j]),
             depth=sha(v$depth[, ,j]),na,percent=sha(p,8L))
})
tests$binary <- compare_tables(do.call(rbind,rows),file.path(replay,"replay_counts.tsv"),"counts")
lines <- grep("^minimum ",readLines("../logs/evoc_release.log"),value=TRUE)
thresholds <- do.call(rbind,lapply(strsplit(lines," "),function(a) as.numeric(a[c(2,4,6,8)])))
colnames(thresholds) <- c("cut","P12","adult","both")
tests$thresholds <- compare_tables(file.path(evoc_tables,"depth.tsv"),as.data.frame(thresholds),"depth")
save_comparison(do.call(rbind,tests),"verification/external/58ac.tsv")
