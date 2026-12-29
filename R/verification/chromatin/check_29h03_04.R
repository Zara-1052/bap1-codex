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
out <- "29_timing/tables"
# Use the 29k overlap-fit bounds for the imported weights. Require
# exact site membership and sample order within each contrast and
# unchanged paired, Welch and chromosome omission signs.
for (kind in c("plot","raw")) {
  prefix <- paste0("timing_",kind,"_")
  keys <- c("population","rule","mode")
  name <- paste0(prefix,"libraries.tsv.gz")
  a <- new(name)
  b <- old(name)
  stopifnot(all(a[rule=="balance_A" & stage=="P12",included==(rep>2L)]),
            all(a[rule=="balance_B" & stage=="P12",included==(rep<=2L)]),
            all(a[stage=="adult" | !rule %in% c("balance_A","balance_B"),included]))
  compare_tables(paste0("29h03_",kind),a[,!"included"],b,c(keys,"region","summary","stage","sample"),
          c("upper","lower","contrast"),atol=2e-8,rtol=2e-10,thresholds=list(contrast=0))
  name <- paste0(prefix,"effects.tsv.gz")
  a <- new(name)
  key <- c(keys,"region","summary")
  fields <- setdiff(names(a),c(key,"p12_n","adult_n"))
  compare_tables(paste0("29h04_",kind),a,old(name),key,fields,atol=2e-8,rtol=2e-10,
              thresholds=list(interaction=0,low=0,high=0,unpaired_low=0,unpaired_high=0,
                     early=0,adult=0,crossed_min=0,crossed_max=0))
  name <- paste0(prefix,"omissions.tsv")
  compare_tables(paste0("29h04_omissions_",kind),new(name),old(name),c(keys,"omitted"),
        c("early","adult","interaction"),atol=2e-8,rtol=2e-10,thresholds=list(interaction=0))
}
print(new("timing_raw_effects.tsv.gz")[population=="primary" & rule=="base" & mode=="map30" & summary=="ratio",
        .(region,early,adult,interaction,low,high)])
