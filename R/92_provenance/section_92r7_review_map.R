# 92_provenance/section_92r7_review_map.R
# Which studies were actually cited by the claim summary and existing reviews?
# Unit  investigation directory and distinct review folder containing a literal reference
# Inputs  the retained FINDINGS.md and the non-Opus-audit review sources
# Outputs  92_provenance/tables/read_scope/{investigation_map,review_mentions}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92r7_review_map.R
# Historical scope check. A citation is not an independent validation.

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "92_provenance/tables/read_scope"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
summary <- paste(readLines("../FINDINGS.md",warn=FALSE),collapse="\n")
investigations <- sort(list.files("../investigations",all.files=TRUE,no..=TRUE),method="radix")
paths <- list.files("../reviews",recursive=TRUE,pattern="[.](md|py|R|sh|tsv)$")
paths <- paths[!startsWith(paths,"opus_audit/")]

# 92r7.1  Record direct references to each investigation -----------------
# Match both a slash after the study and the quoted Python directory
# form. Keep the individual reviewing files for inspecting false positives.
references <- setNames(paste0("investigations/",investigations),investigations)
locations <- rbindlist(lapply(paths,function(path) {
    text <- paste(readLines(file.path("../reviews",path),warn=FALSE),collapse="\n")
    if (!grepl("investigations/",text,fixed=TRUE)) return(NULL)
    hits <- vapply(references,function(prefix)
        grepl(paste0(prefix,"/"),text,fixed=TRUE) || grepl(paste0(prefix,"'"),text,fixed=TRUE),logical(1))
    if (!any(hits)) return(NULL)
    data.table(study=names(references)[hits],folder=sub("/.*","",path),review=paste0("reviews/",path))
}))
write_precise(locations,file.path(out,"review_mentions.tsv"))

# 92r7.2  Count all summary links but each review folder only once --------
# A study can be reviewed despite having no direct link in the final
# findings. The current record includes work written after this audit.
counts <- data.table(study=investigations,FINDINGS_links=vapply(references,function(prefix) {
    x <- gregexpr(paste0(prefix,"/"),summary,fixed=TRUE)[[1L]]
    if (x[1L]== -1L) 0L else length(x)
},integer(1)))
reviews <- locations[,.(reviews=paste(sort(unique(folder),method="radix"),collapse=",")),by=study]
counts[reviews,on="study",reviews:=i.reviews]
counts[is.na(reviews),reviews:="none"]
counts[,directory:=dir.exists(file.path("../investigations",study))]
print(counts[FINDINGS_links==0 & reviews!="none"])
write_precise(counts,file.path(out,"investigation_map.tsv"))
cat("Saved",nrow(counts),"investigations and",nrow(locations),"document mentions under",out,"\n")
