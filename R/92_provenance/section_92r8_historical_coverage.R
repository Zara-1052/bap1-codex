# 92_provenance/section_92r8_historical_coverage.R
# Which claim assignments changed after the first audit review?
# Unit  one manually classified historical claim, with explicit field revisions
# Inputs  literal row declarations in the original coverage-matrix source
# Outputs  92_provenance/tables/read_scope/{historical_matrix,review_changes,
#          coverage_priorities,coverage_units,coverage_totals}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92r8_historical_coverage.R
# These priorities document an earlier investigation. They are not
# completion states or new tasks for the R project.

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
path <- "../reviews/opus_audit/coverage_matrix/gen_coverage.py"
out <- "92_provenance/tables/read_scope"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 92r8.1  Read the human-entered fields without executing the old program --
# The Python syntax reader supplies only the structure of quoted strings,
# names, lists and dictionaries. Resolve the recorded label constants in R.
# No generated matrix or reference totals enter this calculation.
ast <- reticulate::import("ast",convert=FALSE)
convert <- reticulate::py_to_r
nodes <- convert(ast$parse(paste(readLines(path,warn=FALSE),collapse="\n"))$body)
pool <- list()
literal <- function(node) {
    if (inherits(node,"ast.Constant")) return(convert(node$value))
    if (inherits(node,"ast.Name")) {
        id <- convert(node$id)
        if (!id %in% names(pool)) stop("Unknown metadata constant ",id)
        return(pool[[id]])
    }
    if (inherits(node,"ast.List")) return(lapply(convert(node$elts),literal))
    if (inherits(node,"ast.Dict")) {
        keys <- vapply(convert(node$keys),literal,character(1))
        return(setNames(lapply(convert(node$values),literal),keys))
    }
    if (inherits(node,"ast.FormattedValue")) return(literal(node$value))
    if (inherits(node,"ast.JoinedStr"))
        return(paste(vapply(convert(node$values),literal,character(1)),collapse=""))
    if (inherits(node,"ast.BinOp") && inherits(node$op,"ast.Add"))
        return(paste0(literal(node$left),literal(node$right)))
    stop("Unexpected declaration ",class(node)[1L])
}
rows <- list()
for (node in nodes) {
    if (inherits(node,"ast.Assign")) {
        name <- convert(convert(node$targets)[[1L]]$id)
        pool[[name]] <- literal(node$value)
    }
    if (inherits(node,"ast.Expr") && inherits(node$value,"ast.Call")) {
        stopifnot(convert(node$value$func$id)=="add")
        rows[[length(rows)+1L]] <- lapply(convert(node$value$args),literal)
    }
}
fields <- unlist(pool$COLS,use.names=FALSE)
as_rows <- function(records) {
    stopifnot(all(lengths(records)==length(fields)))
    rbindlist(lapply(records,function(x) as.data.table(setNames(x,fields))))
}
first <- as_rows(rows)
new_rows <- as_rows(pool$NEW)
stopifnot(!anyDuplicated(first$row_id),!any(new_rows$row_id %in% first$row_id))

# 92r8.2  Apply each field decision by claim ID, then append the new rows -
# Keep earlier risk and scope labels alongside their replacements. A field
# not mentioned in the revision retains its previous value.
edited <- copy(first)
changes <- list()
for (id in names(pool$REVISE)) {
    index <- match(id,edited$row_id)
    revision <- pool$REVISE[[id]]
    stopifnot(!is.na(index),all(names(revision) %in% fields))
    for (field in names(revision)) {
        old <- edited[[field]][index]
        next_value <- revision[[field]]
        changes[[length(changes)+1L]] <- data.table(row_id=id,field,before=old,after=next_value)
        set(edited,i=index,j=field,value=next_value)
    }
}
final <- rbind(edited,new_rows)
stopifnot(!anyDuplicated(final$row_id),!anyNA(final),!any(grepl("[\t\n]",unlist(final,use.names=FALSE))))
print(new_rows[,.(row_id,claim_status,priority)])
write_precise(rbindlist(changes),file.path(out,"review_changes.tsv"))
# Recreate the tab-delimited historical representation including empty
# trailing fields. This table is a source transcription, not new prose.
file <- file.path(out,"historical_matrix.tsv")
# Python csv.writer did not surround empty strings with quotes. It
# quoted a field only if it contained an actual quote here.
encode <- function(x) ifelse(grepl('"',x,fixed=TRUE),paste0('"',gsub('"','""',x,fixed=TRUE),'"'),x)
lines <- do.call(paste,c(lapply(final,encode),sep="\t"))
writeLines(c(paste(fields,collapse="\t"),lines),file,useBytes=TRUE)
stopifnot(all(lengths(regmatches(readLines(file),gregexpr("\t",readLines(file),fixed=TRUE)))==length(fields)-1L))

# 92r8.3  Separate claim counts from the number of distinct assignments --
# The original exact comparison excluded the label 'done' but counted
# 'done (sibling)' when naming a sibling. Preserve this literal definition.
all <- rbindlist(list(before=first,after=final),idcol="version")
priorities <- all[,.N,by=.(version,priority)]
units <- all[nzchar(wave3_unit),.(n=.N,claims=paste(row_id,collapse=",")),by=.(version,wave3_unit)]
totals <- all[,.(n=.N,assigned=sum(nzchar(wave3_unit)),unassigned=sum(!nzchar(wave3_unit)),
             sibling=sum(!sibling_unit %in% c("none","") & priority!="done")),by=version]
print(priorities)
print(totals)
write_precise(priorities,file.path(out,"coverage_priorities.tsv"))
write_precise(units,file.path(out,"coverage_units.tsv"))
write_precise(totals,file.path(out,"coverage_totals.tsv"))
cat("Saved all",nrow(final),"historical rows and the revision map under",out,"\n")
