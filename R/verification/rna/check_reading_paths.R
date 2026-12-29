# From research/R in mariner_env   Rscript verification/rna/check_reading_paths.R
# Verify the local chapter crosswalk in both directions. The opening
# Takei sections have a separate upstream implementation and coverage
# record, but every section in the shared chapter still needs a direct
# link and a working command in its header.
source("shared/precision.R")
out <- "verification/rna"
roles <- read.delim(file.path(out,"coverage.tsv"),quote="",check.names=FALSE)
stopifnot(all(file.exists(file.path("..",roles$source))))
for (field in c("section","output","evidence")) {
  missing <- which(!file.exists(roles[[field]]))
  if (length(missing)) {
    print(roles[missing,c("source","section","output","evidence")])
    stop("Missing coverage target")
  }
}
roots <- list.dirs(".",recursive=FALSE,full.names=FALSE)
dirs <- roots[grepl("^(1[0-9]_|6[0-57]_|69_(granule_dna|age_transfer)$|94_(chipseeker|scale_review)$|97_(rna_discussion|explanations)$|29_(marker|within_rna|takei|merged_genes)$)",roots)]
files <- list.files(dirs,pattern="\\.R$",recursive=TRUE,full.names=TRUE)
docs <- c(list.files(dirs,pattern="\\.md$",recursive=TRUE,full.names=TRUE),
          list.files(out,pattern="\\.md$",full.names=TRUE),
          list.files(file.path(out,"reports"),pattern="\\.md$",full.names=TRUE))
paths <- do.call(rbind,lapply(docs,function(document) {
  x <- readLines(document,warn=FALSE)
  raw <- unlist(regmatches(x,gregexpr("\\]\\([^)]+\\)",x)))
  href <- sub("^\\]\\((.+)\\)$","\\1",raw)
  href <- href[!grepl("://|^#",href)]
  if (!length(href)) return(NULL)
  local <- file.path(dirname(document),utils::URLdecode(sub("#.*$","",href)))
  if (!all(file.exists(local))) {
    print(data.frame(document,missing=local[!file.exists(local)]))
    stop("Broken local link")
  }
  data.frame(document,target=normalizePath(local,mustWork=TRUE))
}))
# Parse the full source tree without executing any scientific stage.
# Test every literal local source() call separately from header text.
used <- list()
for (file in files) {
  expr <- parse(file=file,keep.source=FALSE)
  lines <- readLines(file,warn=FALSE)
  literal <- unlist(regmatches(lines,gregexpr("source\\([\"'][^\"']+[\"']",lines)))
  if (length(literal)) {
    uses <- sub("source\\([\"']([^\"']+)[\"']","\\1",literal)
    if (!all(file.exists(uses))) stop(file," missing ",paste(uses[!file.exists(uses)],collapse=", "))
    used[[file]] <- data.frame(script=file,dependency=uses)
  }
}
dependencies <- do.call(rbind,used)
sections <- files[startsWith(basename(files),"section_")]
audit <- do.call(rbind,lapply(sections,function(file) {
  header <- readLines(file,n=22,warn=FALSE)
  guides <- sort(unique(paths$document[paths$target==normalizePath(file)]))
  sources <- unique(roles$source[roles$section==file])
  early <- grepl("^29_takei/section_29t0[0-9]",file)
  data.frame(section=file,sha256=digest::digest(file=file,algo="sha256"),
     command=any(grepl(paste("Rscript",file),header,fixed=TRUE)),n_guides=length(guides),
     guide=if(length(guides)) guides[1] else NA_character_,origins=length(sources),
     local_dependencies=sum(dependencies$script==file),takei_upstream=early)
}))
problem <- with(audit,!command | n_guides==0 | (!takei_upstream & origins==0))
write_precise(audit,file.path(out,"numbered_sections.tsv"))
write_precise(dependencies,file.path(out,"local_dependencies.tsv"))
cat(nrow(roles),"roles from",length(unique(roles$source)),"sources\n")
cat(nrow(paths),"local links across",length(docs),"documents\n")
cat(length(files),"R files parsed,",nrow(dependencies),"literal imports found\n")
cat(nrow(audit),"numbered sections including",sum(audit$takei_upstream),"upstream Takei sections\n")
if (any(problem)) {
  print(audit[problem,])
  stop("Inspect missing direction of the source map")
}
