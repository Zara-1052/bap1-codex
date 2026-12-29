# Rscript verification/core/build_index.R
# Make the source map and its searchable local copy. These are reading
# aids for the saved comparisons. They never execute a study.
# Inputs are verification/coverage.tsv and numbered chapter guides.
# Outputs are map.html and separate TSV indexes beside coverage.tsv.
source("shared/precision.R")
dir <- "verification"
ledger <- read.delim(file.path(dir,"coverage.tsv"),colClasses="character",
                     comment.char="",na.strings=character(),quote='"')
stopifnot(all(nchar(ledger$version)==64),all(nzchar(ledger$section)))
ledger$entry <- seq_len(nrow(ledger))+1L

# Distinguish inherited missing data from a full comparison with a
# numerical difference. Keep the study's status and limit intact.
sets <- list(
  agreement=c("matched","verified","historical_matched"),
  differences=c("corrected","correction","historical error","numerical difference",
      "verified with numerical differences","verified with differences","matched with version changes",
      "decimal parsing difference","version change","version difference","qualification","rounding"),
  limits=c("partial","input_missing","missing upstream","blocked","deferred",
      "matched with gap","supplied upstream","matched downstream","verified downstream",
      "matched from retained inputs","inferred","pending"),
  historical=c("superseded","historical_matched","historical error","historical failure",
      "reproduced historical stop","historical","historical stop","protocol"),
  tools=c("retained tool","retained_tool","retained renderer","retained","infrastructure","duplicate"),
  sensitivity=c("sensitivity","verified sensitivity","regenerated draws","extension","independent redraw"),
  records=c("documented"))
unknown <- setdiff(unique(ledger$status),unlist(sets))
if(length(unknown)) stop("Review new status ",paste(unknown,collapse=", "))
raw_status <- ledger$status
members <- sapply(sets,function(labels) raw_status %in% labels)
# A historical folder also identifies old code with an otherwise
# successful check, e.g. a pre-correction version of a comparison.
members[grepl("/(historical|history)/",ledger$section),"historical"] <- TRUE
for (name in c("differences","limits","historical","tools","sensitivity")) {
    part <- ledger[members[,name],c("entry","status","source","version","responsibility",
        "question","section","output","evidence","limits")]
    write_precise(part,file.path(dir,paste0(name,".tsv")))
}
print(colSums(members))

# Each role links to its source, the R calculation or retained tool,
# its result and evidence. Fail on a missing target in any row.
for(field in c("source","section","output","evidence")) {
    path <- sub("#.*$","",ledger[[field]])
    if(field=="source") path <- file.path("..",path)
    missing <- !file.exists(path)
    if(any(missing)) {
        print(head(ledger[missing,c("entry",field)]))
        stop("Resolve missing ",field)
    }
}
chapter <- sub("/.*$","",ledger$section)
ledger$chapter <- ifelse(grepl("^[0-9][0-9]_",chapter),chapter,"shared")
ledger$guide <- ifelse(ledger$chapter=="shared","verification/README.md",paste0(chapter,"/README.md"))
stopifnot(all(file.exists(ledger$guide)))
ledger$filters <- apply(members,1,function(values) paste(names(sets)[values],collapse=" "))
ledger$folder <- dir.exists(ledger$output)

# Embed text safely as JSON. No browser service or external asset is
# required. A file:// reader can browse the adjacent research tree.
json <- jsonlite::toJSON(ledger,dataframe="rows",auto_unbox=TRUE,na="null",digits=NA)
json <- gsub("<","\\u003c",json,fixed=TRUE)
page <- readLines("verification/core/map.html.in",encoding="UTF-8")
stopifnot(sum(page=="@COVERAGE@")==1L)
page[page=="@COVERAGE@"] <- json
writeLines(page,file.path(dir,"map.html"),useBytes=TRUE)
cat(nrow(ledger),"roles and",length(unique(ledger$source)),"source paths in verification/map.html\n")
