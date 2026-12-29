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
# Validate the algebraic zeros with exact small integer fractions.
# With the carry convention an empty pair contributes zero. For
# covered pairs the oriented difference is (a-b)/(a+b) times the
# difference of the two left-side fractions, with a and b fixed.
out <- "29_sides/tables"
direction <- fread("verification/chromatin/fields/29s25_locus_direction.tsv")
collection <- new("side_templates.tsv")
panel <- readRDS(file.path(out,"map30.rds"))
checks <- rbindlist(lapply(seq_len(nrow(direction)),function(i) {
  x <- direction[i]
  v <- panel$values[[x$region]]
  use <- if (x$age=="adult") 9:16 else 1:8
  j <- match(x$id,panel$landmark)
  left <- round(v$left[j,use]*collection$map30[use]/1e6)
  right <- round(v$right[j,use]*collection$map30[use]/1e6)
  total <- left+right
  observed <- total>0
  # The product is an exact common denominator in every flagged
  # case. Bound the largest intermediate including the 16-pair sum.
  denominator <- prod(total[observed])
  stopifnot(32*denominator<2^53)
  pairs <- CJ(ctrl=1:4,mut=5:8)
  pairs <- pairs[observed[ctrl] & observed[mut]]
  terms <- pairs[,left[mut]*(denominator/total[mut])-left[ctrl]*(denominator/total[ctrl])]
  stopifnot(all(terms==round(terms)),sum(terms)==0)
  if (x$field=="contribution_within") stopifnot(all(terms==0))
  cbind(x,n_valid_pairs=length(terms),all_zero=all(terms==0),numerator=sum(terms),denominator=denominator,
        left=paste(left,collapse=","),right=paste(right,collapse=","))
}))
print(checks[,.(n=.N),by=.(field,all_zero,numerator)])
write_precise(checks,"verification/chromatin/fields/29s25_exact_zero.tsv")

