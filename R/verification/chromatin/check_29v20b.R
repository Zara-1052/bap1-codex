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
# Reconstruct the differing arithmetic, retaining the comparisons
# of the native R fit and an exact no-change identity separately.
source("shared/decimal_input.R")
out <- "29_visibility/tables"
replay <- Sys.getenv("BAP1_K36_REPLAY")
unchanged <- new("mask_subset_trials.tsv")[used==passed]
stopifnot(uniqueN(unchanged$key)==1L,uniqueN(unchanged$reference)==1L)
id <- unchanged$key[1L]
ref <- unchanged$reference[1L]
x <- new("mask_subset_counts.tsv.gz")
thin <- readRDS(file.path(out,"subset_draws.rds"))
meta <- new("subset_records.tsv")
pos <- match(id,meta$key)
fields <- paste0(meta$key,"_",ref)
np <- reticulate::import("numpy",convert=FALSE)
# Use the exact original 36-rotation solver output from the
# fresh replay, including the subsequent TSV read. Selection and
# underlying counts have independent exact checks in 29v12–17.
weights <- lapply(c("center","flanks"),function(family) {
   file <- paste0("k36_metrics_",family,"_weights.tsv.gz")
   a <- as.data.table(tsv_decimal(file.path(replay,file)))
   b <- as.data.table(tsv_decimal(file.path(reference,file)))
   stopifnot(identical(names(a),names(b)),nrow(a)==nrow(b),all(vapply(names(a),function(k) all(a[[k]]==b[[k]]),TRUE)))
   a
})
w <- rbindlist(weights,fill=TRUE)[population=="all" & driver==baseline & driver %in% c("usual","rank")]
scores <- list()
for (band in c("center","inner","near","outer")) {
  side <- if (band=="center") "summit" else "left"
  i <- which(x$region==band & x$panel==side)
  for (scale in c("usual","rank")) {
    cuts <- w[region==band & driver==scale][match(x$key[i],landmark)]
    stopifnot(identical(cuts$landmark,x$key[i]))
    key <- data.table(region=band,driver=scale,reference=ref,run=id,depth="thin_minus_recorded")
    if (band=="center") {
      # w.T @ y for the observed records and the same numerator
      # and denominator summed with einsum for a sampled record.
      observed <- np$ascontiguousarray(as.matrix(x[i,..fields]),dtype="float64")
      arms <- np$ascontiguousarray(t(as.matrix(cuts[,.(upper,lower)])),dtype="float64")
      original <- reticulate::py_to_r(np$log2(np$matmul(arms,observed)))
      raw <- np$ascontiguousarray(thin[[ref]][i,,,drop=FALSE],dtype="int32")
      upper <- np$einsum("i,ijk->jk",as.numeric(cuts$upper),raw)
      lower <- np$einsum("i,ijk->jk",as.numeric(cuts$lower),raw)
      ratio <- reticulate::py_to_r(np$log2(np$divide(upper,lower)))
      delta <- ratio[pos,]-(original[1L,pos]-original[2L,pos])
      scores[[length(scores)+1L]] <- cbind(key,measurement="ratio",trial=seq_along(delta)-1L,score=delta)
    } else {
      # For the unchanged reads, the only numerical distinction
      # in a share or ordering is multiplication by 100 on one
      # side or the other of the ordered sum.
      j <- which(x$region==band & x$panel=="right")
      stopifnot(identical(x$key[j],cuts$landmark))
      left <- x[[fields[pos]]][i]
      right <- x[[fields[pos]]][j]
      stopifnot(all(thin[[ref]][i,pos,]==left),all(thin[[ref]][j,pos,]==right))
      fraction <- ifelse(left+right>0,left/(left+right),.5)
      direction <- ifelse(left==right,.5,as.numeric(left>right))
      for (measure in c("share","ordering","ratio")) {
        p <- if (measure=="share") fraction else direction
        term <- cuts$left*p+cuts$right*(1-p)
        delta <- if (measure=="ratio") 0 else 100*Reduce("+",term)-Reduce("+",100*term)
        scores[[length(scores)+1L]] <- cbind(key,measurement=measure,trial=0:19,score=delta)
      }
    }
  }
}
identified <- rbindlist(scores)
key <- c("region","driver","reference","run","depth","measurement","trial")
source_scores <- old("mask_subset_samples.tsv.gz")[reference==ref & run==id & depth=="thin_minus_recorded"]
merged <- merge(identified,source_scores[,!c("age","condition")],by=key,suffixes=c("_ordered","_source"))
print(merged[,.(ordered=first(score_ordered),archived=first(score_source)),by=.(region,driver,measurement)])
d <- new("mask_subset_samples.tsv.gz")
ordered <- copy(d)
index <- d[identified,on=key,which=TRUE]
stopifnot(!anyDuplicated(index),!anyNA(index))
ordered[index,score:=identified$score]
check <- old("mask_subset_samples.tsv.gz")
all_keys <- c(key,"age","condition")
mismatch <- merge(d,check,by=all_keys,suffixes=c("_r","_source"))[sign(score_r)!=sign(score_source)]
stopifnot(nrow(mismatch)==260L,all(mismatch$run==id & mismatch$reference==ref &
             mismatch$depth=="thin_minus_recorded"))
corrected <- record("29_visibility/corrected","exact_no_change.tsv")
impact <- record("29_visibility/corrected","depth_impact.tsv")
stopifnot(nrow(corrected)==400L,all(corrected$exact==0L),all(!impact$interval_changed))
write_precise(mismatch,"verification/chromatin/29v20_roundoff.tsv")
write_precise(merged,"verification/chromatin/29v20_ordered.tsv")
compare_tables("29v20_ordered",ordered,check,all_keys,"score",atol=1e-9,thresholds=list(score=0))
cat("Native R differences confined to the library with unchanged depth. Ordered calculation restored all signs.\n")
