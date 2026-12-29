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
source("29_sides/non_cg_windows.R")
out <- ch_root
noncg <- file.path(retained,"noncg")
ch_script <- fingerprint("../investigations/polycomb/code/side_noncg.py")
pilot_scripts <- fingerprint(c("../investigations/noncg/code/pilot_extract.py",
                               "../investigations/noncg/records/pilot_extract_lexical_error.py"))
sites <- fread("verification/contacts/66d2_every_site.tsv")
stopifnot(all(sites$different==0L),all(sites$maximum==0),nrow(sites)==19*8*3)
h5 <- reticulate::import("h5py",convert=FALSE)
pilot_provenance <- function(ch) {
  path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/noncg/pilot",paste0(ch,".h5"))
  lib <- h5$File(path,"r")
  on.exit(lib$close())
  digest <- reticulate::py_to_r(lib$attrs[["source_sha"]])
  context <- reticulate::py_to_r(lib$attrs[["contexts"]]$tolist())
  stopifnot(digest==pilot_scripts[1L] || (ch %in% paste0("chr",1:9) && digest==pilot_scripts[2L]),
            all(unlist(context)==context_labels),reticulate::py_to_r(lib$attrs[["chromosome"]])==ch)
  data.table(chrom=ch,track=pilot_tracks,source=digest,
     records=vapply(pilot_tracks,function(id)as.numeric(reticulate::py_to_r(lib[[id]]$attrs[["n_obs"]])),0))
}
meta <- rbindlist(lapply(autos,pilot_provenance))
i <- sites[field=="p"][meta,on=c("chr"="chrom","track"),which=TRUE]
stopifnot(!anyNA(i),!anyDuplicated(i),all(meta$records==sites[field=="p"]$n[i]))
write_precise(meta,"verification/chromatin/fields/29s17_inputs.tsv")
for (version in c("combined","pilot")) {
  label <- if (version=="combined") "29s16" else "29s17"
  file <- paste0("side_noncg_",version,"_qc.tsv")
  compare_tables(paste0(label,"_qc"),new(file),old(file),c("chrom","kind","sids"))
  provenance <- list()
  for (ch in autos) {
    prefix <- paste(version,ch,sep="_")
    base <- file.path(noncg,prefix)
    receipt <- jsonlite::read_json(paste0(base,".json"),simplifyVector=TRUE)
    path <- paste0(base,".parquet")
    stopifnot(receipt$script==ch_script,fingerprint(path)==receipt$sha256)
    x <- readRDS(file.path(out,paste0(prefix,".rds")))
    y <- as.data.table(read_parquet(path))
    stopifnot(identical(x$id,y$id))
    # Both calculations add exact source fractions within the same
    # disjoint windows and take double-precision prefix differences.
    # Compare every numerator and all count fields exactly.
    compare_tables(paste0(label,"_",ch),x,y,"id")
    provenance[[ch]] <- data.table(chrom=ch,script=receipt$script,sha256=receipt$sha256,
                           rows=nrow(x),measurements=nrow(x)*(ncol(x)-length(ch_fields)))
  }
  proof <- rbindlist(provenance)
  print(proof[,.(rows=sum(rows),measurements=sum(measurements))])
  write_precise(proof,file.path("verification/chromatin/fields",paste0(label,"_receipts.tsv")))
}
