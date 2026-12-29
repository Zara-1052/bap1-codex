# verification/chromatin/check_23co14_16.R
# Run from research/R with Rscript verification/chromatin/check_23co14_16.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"
a <- "28_specificity/tables"
b <- file.path(corrections,"28_specificity")
releases <- c("float32","width_only","global","local","fixed","corrected")

# Direct counts at added bins, exact draw identities and complete
# eligibility and direction checks. Use 1e-12 absolute for arithmetic
# on saved shares, never for comparisons that alter group membership.
moved <- fread(file.path(difference,"specificity_peak_counts.tsv.gz"))
record <- moved[release=="corrected"]
old <- readRDS(file.path(a,"corrected/null/ub_peaks.rds"))
new <- readRDS(file.path(b,"corrected/null/ub_peaks.rds"))
fields <- grep("^[cm]_[0-9]",names(new),value=TRUE)
actual <- as.matrix(new[,..fields])-as.matrix(old[,..fields])
added <- matrix(0L,nrow(actual),ncol(actual),dimnames=dimnames(actual))
for (chr in paste0("chr",1:19)) {
  path <- file.path("pools",paste0(chr,".rds"))
  before <- readRDS(file.path(a,path))
  corrected <- readRDS(file.path(b,path))
  keep <- setdiff(names(before),"overlay")
  stopifnot(identical(before[keep],corrected[keep]))
  i <- which(record$chrom==chr & record$added_bins!=0L)
  j <- record$bed_start[i]%/%50L+1L
  added[i,] <- before$counts[j,fields,drop=FALSE]
}
stopifnot(all(added==actual),all(rowSums(added)==record$added_counts))
cat(sum(added),"additional peak incidences across",sum(rowSums(added)>0),"peaks checked against each 50 bp bin.\n")
sets <- file.path(difference,"specificity_membership")
fixed <- file.path(difference,"specificity_fixed_controls")
reports <- support <- list()

# Verify both versions' decoded membership totals against the paired
# summaries and every newly reported observed transition. Preserve
# missing band effects when the contributing count changes to zero.
check_ids <- function(positions,events,key) {
  totals <- events[,.(entered=sum(transition=="enter"),left=sum(transition=="leave")),by=key]
  x <- positions[lost+gained>0]
  i <- totals[x,on=key,which=TRUE]
  stopifnot(!anyDuplicated(events,by=c(key,"peak","transition")),nrow(totals)==nrow(x),!anyNA(i),
            all(x$lost==totals$left[i]),all(x$gained==totals$entered[i]))
}
for (release in releases) {
  d <- file.path(sets,release)
  x <- fread(file.path(d,"tails.tsv.gz"))
  y <- fread(file.path(d,"bands.tsv.gz"))
  t <- fread(file.path(d,"tail_peak_ids.tsv.gz"))
  k <- fread(file.path(d,"band_peak_ids.tsv.gz"))
  for (v in list(x,y)) stopifnot(all(v$lost+v$retained==v$before),
       all(v$gained+v$retained==v$after),all(v$moved+v$unchanged_address==v$retained))
  ta <- c("id","null","draw","weighting","rank","sel","held","tail","direction")
  ba <- c("id","band","draw","test")
  check_ids(x[null=="peaks"],t,ta)
  check_ids(y[set=="peaks"],k,ba)
  stopifnot(all(x[startsWith(id,"me3_"),lost+gained+moved]==0L),
            all(y[startsWith(id,"me3_"),lost+gained+moved]==0L))
  for (base in c(a,b)) {
    f <- file.path(base,release,"effects")
    first <- fread(file.path(f,"selection_trace.tsv.gz"))
    first[,id:=paste(universe,subset,tmin,cre,ref,sep="_")]
    if (!"draw" %in% names(first)) first[,draw:=ifelse(null=="peaks","-","pooled")]
    second <- fread(file.path(f,"band_calls.tsv.gz"))
    second[,id:=paste(universe,subset,tmin,cre,ref,sep="_")]
    second[,test:=paste(sel,direction)]
    if (!"draw" %in% names(second)) second[,draw:="pooled"] else second[,band:="primary"]
    before_after <- if(base==a) "before" else "after"
    v <- x[first,on=ta,which=TRUE]
    z <- y[set=="peaks"]
    w <- z[second,on=ba,which=TRUE]
    stopifnot(length(v)==nrow(x),length(w)==nrow(z),!anyNA(v),!anyNA(w),
         all(x[[before_after]][v]==first$n_selected),all(z[[before_after]][w]==second$n_called))
    status <- second[,.(id,test,band,draw,n_called,held_set_excess_called)]
    if (base==a) earlier <- status else {
      paired <- merge(earlier,status,by=ba,suffixes=c("_old","_new"))
      paired[,release:=release]
      support[[release]] <- paired[is.na(held_set_excess_called_old)!=is.na(held_set_excess_called_new)]
    }
  }

  # With fixed quiet draws, observed peak eligibility, selected peak
  # bits and held-out values must equal the new-coordinate analysis.
  retained <- file.path(fixed,release)
  preserved <- fread(file.path(retained,"per_split.tsv.gz"))
  ref <- fread(file.path(b,release,"summary/per_split.tsv.gz"))[universe=="ub"]
  keys <- c("subset","tmin","cre","ref","rank","tail","direction","sel","held")
  ref_index <- ref[preserved,on=keys,which=TRUE]
  stopifnot(!anyNA(ref_index),nrow(preserved)==nrow(ref),!anyDuplicated(ref_index),
            all(ref$n_selected[ref_index]==preserved$n_selected),
            max(abs(ref$held_set_excess[ref_index]-preserved$held_peaks))<1e-12)
  for (file in list.files(file.path(retained,"members"))) {
    held <- readRDS(file.path(retained,"members",file))
    independent <- readRDS(file.path(b,release,"effects/membership",paste0("ub_",file)))$peaks
    stopifnot(identical(held$rows,independent$rows),identical(held$peak_members,independent$tail),
              all(is.finite(held$weights$weights)),all(held$weights$weights>=0))
  }
  for (file in c("tail_changes","band_changes")) {
    z <- fread(file.path(retained,paste0(file,".tsv")))
    error <- z$change_at_fixed_controls+z$additional_change_on_redraw-z$change
    stopifnot(max(abs(error))<1e-12)
  }
  reports[[release]] <- data.table(release,tails=nrow(x),peak_swaps=nrow(t),bands=nrow(y[set=="peaks"]),
    changed_peak_calls=nrow(k),fixed_draw_splits=nrow(preserved))
  print(reports[[release]])
}
summary <- rbindlist(reports)
missing <- rbindlist(support)
print(missing[,.(release,id,n_called_old,n_called_new)])
stopifnot(all(missing$n_called_old==0 | missing$n_called_new==0))
write_precise(missing,file.path(evidence,"23co_missing_bands.tsv"))
write_precise(summary,file.path(evidence,"23co_specificity_membership.tsv"))
cat(sum(summary$tails),"tails,",sum(summary$bands),"replicated calls and",sum(summary$fixed_draw_splits),
    "fixed-control splits checked.\n")
