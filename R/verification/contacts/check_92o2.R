# Rscript verification/contacts/check_92o2.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/overlay"
ref <- "../reviews/opus_audit/upstream"
read <- function(name) fread(file.path(p,paste0(name,".tsv")))
checks <- list()
for (type in c("library_rules","supplied_peaksets")) {
    label <- if (type=="library_rules") "universe" else "universe_peaksets"
    keys <- if (type=="library_rules") c("sheet","minOverlap") else "candidate"
    a <- read(type)
    a[,bp_jaccard:=round(bp_jaccard,4)]
    b <- fread(file.path(ref,"results",paste0("diffbind_",label,".tsv")))
    checks[[type]] <- check_columns(a,b,label,keys=keys)
}
paths <- readLines(file.path(ref,"logs/diffbind_sheet_paths.log"))
ids <- strsplit(grep("bam_exists=",paths,value=TRUE)," ")
b <- rbindlist(lapply(ids,function(x) data.table(SampleID=x[1],bam_exists=x[2]=="bam_exists=yes",
                                               peaks_exist=x[3]=="peaks_exists=yes")))
info <- read("sheets")
checks$files <- check_columns(info[sheet=="6v6"],b,"candidate BAM and peak files",keys="SampleID")
log <- readLines(file.path(ref,"logs/diffbind_sheet_search.log"))
files <- grep("^/data2",log,value=TRUE)
found <- read("normalized_candidates")
file_checks <- merge(data.table(file=files,recorded=TRUE),found,by="file",all=TRUE)
write_precise(file_checks,"verification/contacts/92o2_candidate_files.tsv")
checks$directory <- check_columns(found[file %in% files],data.table(file=files),
                                  "ten archived paths",keys="file")
# The log listed ten paths without a search expression. Identify the
# two further hits against the development tables measured in 91m.
milo <- fread("91_alignment/tables/archived_calls.tsv")[positive=="Conc_late",analysis]
checks$milo <- check_columns(found[!file %in% files,.(analysis=sub("_normalized_counts[.]csv$","",basename(file)),
    control_development)],data.table(analysis=milo,control_development=TRUE),"additional age contrasts",keys="analysis")
stopifnot(!any(found$adult_genotype_candidate))
starts <- grep("^== ",log)
expected <- rbindlist(lapply(starts,function(i) {
    subset <- log[findInterval(seq_along(log),starts)==match(i,starts)]
    sample <- grep("^P[[:digit:]]+",subset,value=TRUE)
    data.table(sheet_file=sub("^== ","",log[i]),SampleID=sub(",.*","",sample),
               Condition=sub(".*,","",sample))
}))
checks$labels <- check_columns(info[startsWith(sheet,"names")],expected,"peak-only sheets",
                       keys=c("sheet_file","SampleID"))
write_comparisons(checks,"92o2.tsv")
