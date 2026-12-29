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
source("29_reference/chip_sources.R")
out <- public_root
# Reconcile source files against acquisition logs, not a second
# copy of the local parser output.
logs <- list.files("../investigations/polycomb/logs",pattern="[.]log$",full.names=TRUE)
records <- unlist(lapply(logs,function(path) grep("^[a-f0-9]{64}  (GSE|elife-)",readLines(path,warn=FALSE),value=TRUE)))
received <- unique(data.table(file=substring(records,67L),sha256=substr(records,1L,64L)))
x <- new("source_files.tsv")
compare_tables("29f01_receipts",x[,.(file,sha256)],received[file %in% x$file],"file")
for (name in c("matlik_manifest","matlik_pairs","laas_manifest","laas_original_files")) {
  file <- paste0(name,".tsv")
  key <- if (name=="matlik_pairs") "ip" else "gsm"
  compare_tables(paste0("29f01_",name),new(file),old(file),key)
}
# Verify exact grids on every re-read source. Missing BigWigs have
# no regenerated raw read errors. Keep their previously reported
# maxima separate from measurements actually compared.
summary <- new("chip_tiles.tsv")
for (id in summary[original==TRUE,gsm]) {
  original <- read_npz(file.path(chip_archive,paste0(id,".npz")),autos)
  differences <- rbindlist(lapply(autos,function(chr) {
    a <- chip_tiles(id,chr,id)
    b <- original[[chr]]
    stopifnot(length(a)==length(b))
    data.table(chrom=chr,n=length(a),changed=sum(a!=b),largest=max(abs(a-b)))
  }))
  print(differences[,.(gsm=id,n=sum(n),changed=sum(changed),largest=max(largest))])
  fwrite(differences,file.path("verification/chromatin/fields",paste0("29f02_",id,".tsv")),sep="\t")
  stopifnot(sum(differences$changed)==0L)
}
for (label in c("matlik","laas")) {
  x <- summary[study==label]
  y <- old(paste0(label,"_tracks.tsv"))
  fields <- setdiff(names(y),c("spot_checks","max_error"))
  compare_tables(paste0("29f02_profiles_",label),x[,..fields],y[,..fields],"gsm",
                 c("fraction_zero","mean","median","q99"),atol=1e-7,rtol=1e-7)
  if (any(x$original)) {
    f <- c("gsm","spot_checks","max_error")
    compare_tables(paste0("29f02_probes_",label),x[original==TRUE,..f],y[gsm %in% x[original==TRUE,gsm],..f],
                   "gsm","max_error",atol=2e-14)
  }
}
print(summary[,.(n=.N,tiles=sum(tiles),spot_checks=sum(spot_checks)),by=.(study,original)])
# The pilot left the first full zero interval for each of four
# Mätlik sources. Compare only what those observations can verify.
log <- readLines("../investigations/polycomb/logs/matlik_inspect.log")
paths <- grep("^/data2/codex/work/scratch/polycomb/GSM[0-9]+.bw",log,value=TRUE)
ids <- sub("[.]bw.*","",basename(paths))
zeros <- grep("^chr1 0 50000 1",log,value=TRUE)
stopifnot(length(ids)==4L,length(zeros)==4L)
for (i in seq_along(ids)) {
  terminal <- as.integer(sub("^chr1 0 50000 1 [(][(]0, ([0-9]+), 0[.]0.*","\\1",zeros[i]))
  y <- chip_tiles(ids[i],"chr1",character())
  n <- terminal%/%1000L
  stopifnot(all(y[1:n]==0))
  cat(ids[i],n,"full zero-signal tiles in logged first interval\n")
}
for (file in c("ramesh_promoters","ramesh_lists","ramesh_gene_map")) {
  path <- paste0(file,".tsv.gz")
  x <- new(path)
  y <- old(path)
  if (file=="ramesh_gene_map") {
    key <- "name"
  } else {
    # Repeated promoters and duplicated list entries are real.
    x[,position:=.I]
    y[,position:=.I]
    key <- "position"
  }
  numeric <- names(x)[vapply(x,is.double,TRUE)]
  compare_tables(paste0("29f03_",file),x,y,key,numeric,atol=2e-13)
}
print(new("ramesh_lists.tsv.gz")[text==FALSE])
