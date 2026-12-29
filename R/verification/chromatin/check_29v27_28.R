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
out <- "29_visibility/tables"
keys <- c("landmark","part")
x <- new("visibility_quiet.tsv.gz")
y <- old("visibility_quiet.tsv.gz")
# Keep integer visibility counts exact even at the even-width center.
z <- new("quiet_integer_counts.tsv.gz")
stopifnot(identical(x$landmark,y$landmark),identical(z$landmark,y$landmark),
      all(y$end-y$start==4000L))
columns <- c(mask401="m401",mask1001="m1001",fraction="masked",clear_mid="mid",clear_max="longest",
     interruptions="runs",usable180="u180",usable350="u350")
lengths <- c(401,1001,4000,4000,4000,1,4000,4000)
for (j in seq_along(columns))
   stopifnot(all(round(y[[names(columns)[j]]]*lengths[j])==z[[columns[j]]]))
values <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c("start","end","n_read_max","interruptions"))
compare_tables("29v27_quiet",x,y,keys,values,atol=1e-10)
# Allow a 1e-9 absolute discrepancy through estimated weights.
for (name in c("support.tsv","weights.tsv.gz","ratios.tsv")) {
  file <- paste0("visibility_quiet_",name)
  a <- new(file)
  b <- old(file)
  keys <- intersect(c("test","mode","landmark","part","group","mark","platform"),names(b))
  fields <- setdiff(names(b)[vapply(b,is.numeric,TRUE)],c("n","n_case","n_other","start","end"))
  limits <- if (name=="weights.tsv.gz") list(high=0,low=0) else
                        list(ratio=1,low=1,high=1,chr_low=1,chr_high=1)
  compare_tables(paste0("29v28_",sub("[.].*","",name)),a,b,keys,fields,atol=1e-9,thresholds=limits)
}
stopifnot(!nrow(new("visibility_quiet_unsupported.tsv")),!nrow(old("visibility_quiet_unsupported.tsv")))
cat("All windows, visibility counts and fitted pair comparisons verified.\n")
