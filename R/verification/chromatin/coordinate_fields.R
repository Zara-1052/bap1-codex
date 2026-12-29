# verification/chromatin/coordinate_fields.R
# Inspect every non-key field under the two start conventions. Preserve
# exact comparisons of discrete values. Here a nonzero difference is
# an observation about two alternative measurements. It is not assessed
# against an equivalence tolerance. Missing changes are separate.
audit_fields <- function(old,new,id,label) {
  stopifnot(setequal(names(old),names(new)),all(id %in% names(old)))
  if (anyDuplicated(old,by=id) || anyDuplicated(new,by=id)) {
    print(head(old[duplicated(old,by=id),..id]))
    print(head(new[duplicated(new,by=id),..id]))
    stop("Repeated key in ",label)
  }
  # Independent lookup, without relying on sort order from the R comparison.
  index <- new[old,on=id,which=TRUE]
  if (nrow(old)!=nrow(new) || anyNA(index)) {
    print(head(old[!new,on=id]))
    print(head(new[!old,on=id]))
    stop("Unpaired records in ",label)
  }
  rows <- lapply(setdiff(names(old),id),function(field) {
    a <- old[[field]]
    b <- new[[field]][index]
    missing <- is.na(a)!=is.na(b)
    both <- !is.na(a) & !is.na(b)
    changed <- both & (a!=b)
    number <- is.numeric(a) && is.numeric(b) && !inherits(a,"Date")
    direction <- if (number) sum(both & sign(a)!=sign(b)) else NA_integer_
    largest <- NA_real_
    position <- which(changed | missing)[1L]
    if (number && any(both)) {
      difference <- rep(0,length(a))
      difference[changed] <- abs(as.numeric(b[changed])-as.numeric(a[changed]))
      largest <- max(difference)
      if (largest>0) position <- which.max(difference)
    }
    affected <- if (is.na(position)) NA_character_ else
      paste(vapply(id,function(k) as.character(old[[k]][position]),""),collapse="|")
    data.table(table=label,match_by=paste(id,collapse="|"),field,rows=length(a),paired=sum(both),
               changed=sum(changed),changed_missing=sum(missing),changed_sign=direction,
               max_abs=largest,example=affected)
  })
  rbindlist(rows)
}
audit_export <- function(old_dir,new_dir,name,id) {
  old <- fread(file.path(old_dir,name),na.strings="NA",integer64="double")
  new <- fread(file.path(new_dir,name),na.strings="NA",integer64="double")
  audit_fields(old,new,id,name)
}
# Use byte identity for tables expected to be completely invariant.
# This test also requires identical row and field order and precision.
unchanged_files <- function(before,after,files) {
  stopifnot(length(files)>0L)
  old <- unname(tools::md5sum(file.path(before,files)))
  new <- unname(tools::md5sum(file.path(after,files)))
  receipt <- data.table(file=files,previous=old,workbook=new,same=old==new)
  if (anyNA(receipt$same) || !all(receipt$same)) {
    print(receipt[is.na(same) | !same])
    stop("Unexpected difference in files under ",after)
  }
  receipt
}
