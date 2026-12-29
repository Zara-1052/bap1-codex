source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_position/tables"
replay <- Sys.getenv("BAP1_POSITION_REPLAY")
proof <- "verification/chromatin"
# As in 29c18 allow 2e-9 absolute plus 1e-10 relative
# for independent GLMs and resampled sums. Every zero rule,
# unit denominator and conditioning decision is exact.
key <- c("region","match","baseline")
differences <- list()
for (stage in c("initial","normal","all")) {
  folder <- if (stage=="initial") reference else file.path(replay,stage)
  for (field in c("age","effects","samples")) {
    id <- if (field=="age") key else c(key,"marker","zero",if (field=="samples") "key")
    file <- paste0("position_marks_",stage,"_",field,if (field=="samples") ".tsv.gz" else ".tsv")
    x <- new(file)
    y <- record(folder,file)
    values <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(id,"n","n_all","libraries"))
    thresholds <- intersect(c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high"),values)
    compare_tables(paste0("29ps_",stage,"_",field),x,y,id,values,2e-9,1e-10,
       thresholds=setNames(rep(list(0),length(thresholds)),thresholds))
    if (field=="age") next
    aligned <- merge(x,y,by=id,suffixes=c("_R","_source"))
    # Some pooled ratios are constrained to zero by design.
    for (v in intersect(c("pooled_ratio_all","sample_ratio_all"),values)) {
      a <- aligned[[paste0(v,"_R")]]
      b <- aligned[[paste0(v,"_source")]]
      i <- which(sign(a)!=sign(b))
      if (length(i)) differences[[length(differences)+1L]] <- cbind(aligned[i,..id],
             field=v,stage=stage,conditioned=aligned$conditioned_R[i],R=a[i],source=b[i])
    }
  }
}
if (length(differences)) {
  d <- rbindlist(differences,fill=TRUE)
  print(d[,.(rows=.N,max_R=max(abs(R)),max_source=max(abs(source))),by=.(stage,field,conditioned)])
  write_precise(d,file.path(proof,"29ps01_conditioned_signs.tsv"))
  stopifnot(all(d$conditioned),max(abs(c(d$R,d$source)))<1e-8)
}
