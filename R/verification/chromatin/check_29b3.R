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
out <- "29_polycomb/tables/rings"
support <- new("ring_n.tsv")
compare_tables("29b3_coverage",support,old("ring_n.tsv"),c("ring","chrom"))
# All keys, flags and integer denominators must agree. Binary32
# measurement fields are compared exactly as stored, including NA.
checks <- list()
for (i in seq_len(nrow(support))) {
  key <- paste(support$ring[i],support$chrom[i],sep="_")
  observed <- readRDS(file.path(out,paste0(key,".rds")))
  archived <- as.data.table(read_parquet(file.path(retained,"rings",paste0(key,".parquet"))))
  stopifnot(identical(names(observed),names(archived)),identical(observed$landmark,archived$landmark),
            !anyDuplicated(observed$landmark))
  detail <- rbindlist(lapply(names(observed),function(k) {
    a <- observed[[k]]
    b <- archived[[k]]
    different <- which(xor(is.na(a),is.na(b)) | (a!=b))
    if (length(different)) {
      j <- different[1L]
      cat(key,k,observed$landmark[j],sprintf("%.17g",a[j]),sprintf("%.17g",b[j]),"\n")
    }
    data.table(field=k,n=length(a),missing=sum(is.na(a)),changed=length(different),
         max_abs=if (is.numeric(a)) max(c(0,abs(a-b)),na.rm=TRUE) else 0)
  }))
  checks[[key]] <- detail
  cat(key,nrow(observed),"rows",ncol(observed),"columns",sum(detail$changed),"differences\n")
  if (any(detail$changed)) {
    fwrite(detail,file.path("verification/chromatin/fields",paste0("29b3_",key,"_first.tsv")),sep="\t")
    stop("First failure in ",key)
  }
}
detail <- rbindlist(checks,idcol="panel")
fwrite(detail,"verification/chromatin/fields/29b3_rings.tsv.gz",sep="\t")
print(detail[,.(fields=.N,values=sum(n),changed=sum(changed),missing=sum(missing),largest=max(max_abs))])
print(new("direct_probes.tsv")[,.(probes=.N,largest=max(largest_gap))])
