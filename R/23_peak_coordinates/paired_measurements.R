# 23_peak_coordinates/paired_measurements.R
# Preserve the assay keys in the two measurements. Explicitly declare
# the experimental unit for each use. The only allowed repeated labels
# have a separate occurrence number in the input tables.
paired_rows <- function(before,after,keys) {
  old <- copy(as.data.table(before))
  new <- copy(as.data.table(after))
  stopifnot(length(keys)>0L,all(keys %in% names(old)),all(keys %in% names(new)))
  for (x in list(old,new)) if (anyDuplicated(x,by=keys)) {
    print(head(x[duplicated(x,by=keys),..keys]))
    stop("Ambiguous experimental unit")
  }
  old_only <- old[!new,on=keys]
  new_only <- new[!old,on=keys]
  if (nrow(old_only)+nrow(new_only)>0L) {
    print(head(old_only))
    print(head(new_only))
    stop("Membership changed. Compare the unpaired rows before using a paired contrast.")
  }
  setorderv(old,keys)
  setorderv(new,keys)
  stopifnot(all(vapply(keys,function(x) identical(old[[x]],new[[x]]),logical(1))))
  list(as_read=old,workbook=new)
}

# A difference in the original unit of a numeric measurement. Keep
# unobserved results separate, including values that become estimable.
# Preserve the sign of zero as its own case when comparing directions.
measurement_changes <- function(before,after,keys,fields) {
  aligned <- paired_rows(before,after,keys)
  key_values <- aligned$as_read[,..keys]
  rbindlist(lapply(fields,function(field) {
    a <- aligned$as_read[[field]]
    b <- aligned$workbook[[field]]
    stopifnot(is.numeric(a),is.numeric(b))
    cbind(key_values,data.table(measure=field,as_read=a,workbook=b,change=b-a,
          changed_missing=is.na(a)!=is.na(b),changed_sign=sign(a)!=sign(b)))
  }))
}

# The same genomic territory may be partitioned differently in the two
# analyses. Intersect zero-based, half-open bin runs. A single unit can
# overlap several units in the other version. Retain each common piece.
common_territory <- function(old,new) {
  old <- old[,.(chrom,b0,last=b1-1L,old_id=seg,old_label=ovl)]
  new <- new[,.(chrom,b0,last=b1-1L,new_id=seg,new_label=ovl)]
  setkey(new,chrom,b0,last)
  pieces <- foverlaps(old,new,nomatch=NULL)
  pieces[,begin:=pmax(b0,i.b0)]
  pieces[,finish:=pmin(last,i.last)+1L]
  pieces[,bins:=finish-begin]
  pieces[,same_bounds:=b0==i.b0 & last==i.last]
  old_size <- pieces[,.(n=sum(bins)),by=old_id]
  new_size <- pieces[,.(n=sum(bins)),by=new_id]
  stopifnot(all(pieces$bins>0L),
            all(old_size$n[match(old$old_id,old_size$old_id)]==old$last-old$b0+1L),
            all(new_size$n[match(new$new_id,new_size$new_id)]==new$last-new$b0+1L))
  pieces[,.(chrom,start=begin*50L,end=finish*50L,bins,old_id,new_id,old_label,new_label,same_bounds)]
}
