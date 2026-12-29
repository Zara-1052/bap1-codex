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
source("verification/chromatin/compare_29s.R")
source("29_marker_signals/marker_measurements.R")
d <- marker_profiles()
archive <- reference
ub <- Sys.getenv("BAP1_UB_REPLAY")
for (mark in c("early","adult",marker_cases)) {
  x <- marker_inputs(mark)
  source <- if (mark=="ub") file.path(ub,"raw_counts") else file.path(retained,"raw_counts")
  for (j in seq_len(nrow(x$meta))) {
    key <- x$meta$key[j]
    path <- file.path(source,paste0(key,".parquet"))
    info <- jsonlite::read_json(file.path(source,paste0(key,".json")),simplifyVector=TRUE)
    stopifnot(fingerprint(path)==info$sha256,x$meta$sha256[j]==info$source)
    table <- as.data.table(read_parquet(path,c("landmark",paste0(marker_modes,"_local"))))
    i <- match(d$landmark,table$landmark)
    stopifnot(!anyNA(i))
    for (mode in marker_modes) {
      n <- table[[paste0(mode,"_local")]][i]
      measured <- x$measurements[[mode]]
      stopifnot(measured$total[j]==info[[mode]],all(n==measured$n[,j]),
                all(n*1e6/info[[mode]]==measured$rate[,j]))
    }
  }
  cat(mark,nrow(d)*nrow(x$meta)*length(marker_modes),"summit counts and CPM exact\n")
}
for (mark in marker_cases) {
  reference <- if (mark=="ub") ub else archive
  out <- marker_folder(mark)
  key <- c("assay","group","mode","area","summary")
  prefix <- paste0("side_",mark,"_fixed")
  limits <- c("estimate","low","high","chr_low","chr_high","welch_low","welch_high")
  side_check(paste0("29ms06_",mark),paste0(prefix,".tsv.gz"),key,
             c("n_eligible","n_upper","n_lower","df"),limits)
  side_check(paste0("29ms06_",mark,"_samples"),paste0(prefix,"_libraries.tsv.gz"),
             c(key,"key"),"rep","contrast")
}
