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
out <- "29_coding/tables"
given <- new("coding_methyl_associations.tsv")
native <- new("native","coding_methyl_associations.tsv")
key <- c("model","group","predictor","outcome")
audit <- merge(given,native,by=key,suffixes=c("_original","_native"))
stopifnot(nrow(audit)==nrow(given),!anyDuplicated(audit,by=key))
diagnostics <- rbindlist(lapply(c("rho","rho_low","rho_high","pearson","low","high","R2cv"),function(name) {
  x <- audit[[paste0(name,"_original")]]
  y <- audit[[paste0(name,"_native")]]
  cbind(audit[,..key],field=name,original=x,native=y,difference=x-y,sign_changed=sign(x)!=sign(y))
}))
print(diagnostics[,.(max_difference=max(abs(difference)),different=sum(abs(difference)>2e-11),
                     changed_direction=sum(sign_changed)),by=field])
write_precise(diagnostics,"verification/chromatin/29c21_rank_differences.tsv")
a <- readRDS(file.path(out,"tail_membership.rds"))
b <- readRDS(file.path(out,"native/tail_membership.rds"))
stopifnot(identical(names(a),names(b)))
changes <- list()
for (model in names(a)) for (label in names(a[[model]])) {
  left <- a[[model]][[label]]
  right <- b[[model]][[label]]
  compare <- merge(left[,.(id,low)],right[,.(id,low)],by="id",all=TRUE)
  changes[[length(changes)+1L]] <- data.table(model=model,group=label,n_original=nrow(left),n_native=nrow(right),
          missing=sum(is.na(compare$low.x) | is.na(compare$low.y)),
          moved=sum(compare$low.x!=compare$low.y,na.rm=TRUE))
}
print(rbindlist(changes))
write_precise(rbindlist(changes),"verification/chromatin/29c21_tail_changes.tsv")
