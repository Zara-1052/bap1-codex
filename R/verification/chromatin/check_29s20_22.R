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
source("29_sides/label_responses.R")
folder <- Sys.getenv("BAP1_SIDE_LABELS")
compare_tables("29s20_libraries",new("label_libraries.tsv"),old("label_libraries.tsv"),c("mark","order"))
allowed <- readRDS(file.path(out,"allowed_labels.rds"))
for (name in names(allowed)) {
  label <- allowed[[name]]
  original <- record(folder,paste0(name,".tsv"))
  compare_tables(paste0("29s20_",name),label$labels,original,"code")
  coeff <- readBin(file.path(folder,paste0(name,".bin")),"double",n=length(label$coefficients),endian="little")
  stopifnot(identical(as.numeric(label$coefficients),coeff),identical(label$labels$code,original$code))
}
panels <- readRDS(file.path(out,"label_assignments.rds"))
compare_weights <- function(band) {
  x <- record(folder,paste0(band,".tsv"))
  d <- if (band=="center") timing_cohort() else side_key()
  ids <- if (band=="center") panels$center else panels$paired
  stopifnot(identical(x$landmark,ids),identical(ids,d$landmark),identical(x$chrom,d$chrom),all(x$center==d$center))
  con <- file(file.path(folder,paste0(band,".bin")),"rb")
  on.exit(close(con))
  reports <- list()
  for (j in seq_along(panels$fits[[band]])) {
    w <- panels$fits[[band]][[j]]
    n <- length(w$selected)
    actual <- cbind(w$first,w$second)
    previous <- matrix(readBin(con,"double",n=n*3L,endian="little"),ncol=3L)
    diff <- abs(previous[,2:3]-actual)
    bad <- which(w$selected!=previous[,1L] | rowSums((actual>0)!=(previous[,2:3]>0))>0L)
    if (length(bad)) stop(band," orientation or selection changed in labeling ",j," at ",w$selected[bad[1L]])
    reports[[j]] <- data.table(region=band,code=allowed$K36$labels$code[j],n=n,
          max_error=max(diff),example=ids[w$selected[which.max(apply(diff,1L,max))]])
  }
  stopifnot(!length(readBin(con,"raw",n=1L)))
  rbindlist(reports)
}
weights <- rbindlist(lapply(names(panels$fits),compare_weights))
write_precise(weights,"verification/chromatin/fields/29s21_split_weights.tsv")
print(weights[,.(assignments=.N,selected=sum(n),error=max(max_error)),by=region])
stopifnot(all(weights$max_error<=2e-10))
key <- c("region","scale","scope")
for (scale in c("plot","map30")) {
  signal <- center_outcomes(scale,timing_cohort())
  previous <- unlist(lapply(age_labels,function(age)
     readBin(file.path(folder,paste0(scale,"_",age,".bin")),"double",n=nrow(signal)*8L,endian="little")))
  cat(scale,length(signal),"central library cells, maximum error",max(abs(signal-previous)),"\n")
  stopifnot(identical(as.numeric(signal),as.numeric(previous)))
  names <- paste0("label_",scale,"_")
  label <- paste0("29s22_",scale,"_")
  side_check(paste0(label,"K36"),paste0(names,"K36.tsv"),c(key,"code"),
       c("n_sites","retained_mutants","selected","side1","side2"),c("P12","adult","interaction"))
  side_check(paste0(label,"K27"),paste0(names,"K27.tsv"),c(key,"code","stage"),"retained_mutants","estimate")
  side_check(paste0(label,"observed"),paste0(names,"observed.tsv"),key,c("p12_n","adult_n"),effect_limits)
  side_check(paste0(label,"assigned"),paste0(names,"weights.tsv.gz"),c(key,"landmark"),
             signs=c("first","second"),rtol=0)
  side_check(paste0(label,"order"),paste0(names,"summary.tsv"),c(key,"reassigned","quantity","stage"),
             c("n","le","ge","n_balanced"),"observed")
}
