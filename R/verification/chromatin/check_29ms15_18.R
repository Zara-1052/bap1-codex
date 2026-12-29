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
source("verification/chromatin/directions_29s.R")
source("29_marker_signals/repeatability.R")
out <- size_root
folder <- Sys.getenv("BAP1_SIZE_REPLAY")
x <- readRDS(file.path(out,"size_input.rds"))
source <- record(folder,"genes.tsv.gz")
d <- x$genes
stopifnot(identical(source$id,d$id))
continuous <- names(source)[5:14]
compare_tables("29ms15_genes",d[,names(source),with=FALSE],source,"id",continuous,atol=1e-12,rtol=1e-12)
for (column in continuous)
  stopifnot(identical(rank(d[[column]],na.last="keep"),rank(source[[column]],na.last="keep")))
for (mask in names(x$panels)) {
  selected <- d[x$panels[[mask]],.(id,long)]
  previous <- record(folder,paste0(mask,".tsv.gz"))
  stopifnot(identical(selected$id,previous$id),identical(selected$long,previous$long))
}
m <- readBin(file.path(folder,"draws.bin"),"integer",n=length(x$draws),endian="little")
stopifnot(identical(colnames(x$draws),paste0("chr",1:19)),all(as.numeric(x$draws)==m))
cat(length(x$panels),"complete masks,",nrow(x$draws),"chromosome multiplicity vectors exact\n")

# Reproduce each of the 4,000 chromosome comparisons before taking
# percentiles. The block covariance formulas subtract raw moments.
# Allow 2e-10 plus 2e-8 relative for floating cancellation and the
# logistic mass differences. The sign of each estimate and each
# published interval endpoint remains an exact decision.
original <- record(folder,"intervals.tsv")
initial <- readRDS(file.path(out,"size_overview_draws.rds"))
adjusted <- readRDS(file.path(out,"size_match_draws.rds"))
details <- rbindlist(lapply(seq_len(nrow(original)),function(i) {
  r <- original[i]
  if (is.na(r$assigned)) values <- initial[[paste(r$panel,r$size,r$metric)]] else
    values <- adjusted[[paste(r$panel,r$assigned,r$method,r$size,r$metric)]]
  y <- readBin(file.path(folder,paste0(r$index,".bin")),"double",n=4001L,endian="little")
  stopifnot(length(values)==length(y),length(y)==4001L)
  errors <- abs(values-y)
  changed <- sum(xor(is.na(y),is.na(values)))
  diff <- which.max(replace(errors,is.na(errors),0))
  data.table(index=r$index,panel=r$panel,metric=r$metric,missing=changed,
       beyond=sum(errors>2e-10+2e-8*abs(y),na.rm=TRUE),maximum=max(errors,na.rm=TRUE),
       signs=sum(sign(y)!=sign(values),na.rm=TRUE),position=diff-1L)
}))
print(details[,.(series=.N,missing=sum(missing),beyond=sum(beyond),maximum=max(maximum),signs=sum(signs))])
write_precise(details,"verification/chromatin/fields/29ms16_all_draws.tsv")
stopifnot(all(details$missing==0L),all(details$beyond==0L),all(details$signs==0L))
key <- c("panel","size","metric")
side_check("29ms16_overview","me1_size_overview.tsv",key,measures=c("estimate","low","high"),
           signs=c("estimate","low","high"))
key <- c("panel","assigned","readout","method")
compare_tables("29ms17_failed",new("me1_size_matching_failed.tsv"),old("me1_size_matching_failed.tsv"),key)
side_check("29ms17_support","me1_size_support.tsv",key,c("n","long","short"))
side_signs("29ms17_support","me1_size_support.tsv",key,c("log2_reads_me1","log2_reads_me3","log2_held_me1","log2_held_me3"),
  function(d,q)d$method!="raw" & startsWith(q,"log2_reads"))
side_check("29ms17_weights","me1_size_weights.tsv.gz",c(key,"id"),signs=c("long","short"),rtol=0)
side_check("29ms17_matched","me1_size_matches.tsv",c(key,"size","metric"),
          measures=c("estimate","low","high"),signs=c("estimate","low","high"))
counts <- new("thinning_counts.tsv.gz")
compare_tables("29ms18_draws",counts,record(folder,"thin.tsv"),c("bp","iteration","mark"))
cat(sum(counts[iteration>=0,n*samples]),"thinned integer cells verified by full-matrix checksums\n")
side_check("29ms18_thinned","me1_size_thinning.tsv",c("bp","iteration","kind"),
    measures=c("repeat_me1","repeat_me3","pearson","rank"),signs=c("repeat_me1","repeat_me3","pearson","rank"),
    atol=1e-12,rtol=0)
