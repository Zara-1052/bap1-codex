# Rscript verification/contacts/check_92f4.R
# Which scripts could read the historical half-pair files or swapped
# tracks? Preserve file and line location. The source-tree snapshot
# postdates the original checks, so changed text is expected.
source("verification/contacts/compare.R")
d <- "verification/contacts"
u <- "../reviews/opus_audit/upstream/verify/logs"
j <- "../reviews/opus_audit/code_main/verify/logs"
record <- fread("verification/reference_files.tsv")
names <- record[!startsWith(source,"reviews/opus_audit/") & !startsWith(source,"R/") &
        grepl("[.](py|[rR]|sh|md)$",source),source]
stopifnot(!any(startsWith(names,"R/")))
# Recreate each grep's candidate paths without reproducing any private text.
find_sources <- function(f) {
    x <- readLines(file.path("..",f),warn=FALSE)
    patterns <- if (endsWith(f,".md")) c(quoted="0[.]374, [+]0[.]164|[+]0[.]374") else
        c(half="retained/opus/fragments(?!_me3_adult)",plots="genomewide_plots")
    if (endsWith(f,".py") && grepl("^(investigations/|code/)",f))
        patterns <- c(patterns,direct="retained/opus/fragments([^_]|$)")
    if (grepl("^investigations/temporal_order/code/.*[.]py$",f))
        patterns <- c(patterns,timing="peak_counts[.]tsv|element_effects[.]tsv|libraries[.]tsv")
    if (grepl("^investigations/.*[.]py$",f))
        patterns <- c(patterns,compartment="compartment/(counts_|unit_effects|summary|matched)")
    if (grepl("^investigations/ub_composition/other_assays/code/.*[.]py$",f))
        patterns <- c(patterns,other="REF_FRAGS|SCRATCH|PAIRS =")
    if (grepl("ub_composition/code/(hox_snr_check|figure_polycomb)[.]py$",f))
        patterns <- c(patterns,inputs="read_csv|read_parquet")
    if (endsWith(f,"temporal_order/code/summit_profiles.py")) patterns <- c(patterns,adult="L = L\\[")
    if (endsWith(f,"ub_composition/code/figure_main.py")) patterns <- c(patterns,adult="mc = mc\\[")
    if (grepl("^investigations/(ub_composition/code/(composition|crosstab|compartment_axis)|temporal_order/code/temporal)[.]py$",f))
        patterns <- c(patterns,mask="(?i)cre|blacklist|clean|artifact",
                      mask_word="(?i)\\b(cre|blacklist|clean|artifacts?|cre_artifact_blacklist)\\b")
    rbindlist(lapply(names(patterns),function(k) {
        at <- grep(patterns[[k]],x,perl=TRUE)
        if (length(at)) data.table(test=k,path=f,line=at)
    }))
}
current <- rbindlist(lapply(names,find_sources))
write_precise(current,file.path(d,"92f4_current.tsv"))
# Extract paths from the frozen historical command output. Standalone
# file-name grep and grep with a line number have different formats.
read_scope <- function(file,labels) {
    x <- readLines(file)
    starts <- grep("^==",x)
    stopifnot(length(starts)==length(labels))
    rbindlist(lapply(seq_along(starts),function(i) {
        if (!nzchar(labels[i])) return(NULL)
        subset <- x[findInterval(seq_along(x),starts)==i]
        path <- grep("^/data2/codex/research/",subset,value=TRUE)
        if (length(path)) data.table(test=labels[i],
            path=sub(":.*","",sub("^/data2/codex/research/","",path)))
    }))
}
earlier <- rbind(read_scope(file.path(j,"scope_and_state.log"),
                  c("","","half","other","inputs","plots","quoted")),
                 read_scope(file.path(u,"consumers.log"),
                  c("direct","timing","","compartment")),
                 read_scope(file.path(u,"up2_static_checks.log"),
                  c("mask","mask_word","","","","")))
# The two original single-file grep calls recorded a line number only.
# Attach the filenames spelled out by those commands if their filters exist.
consumer_log <- readLines(file.path(u,"consumers.log"))
stopifnot(any(grepl('L.age == "adult"',consumer_log,fixed=TRUE)),
          any(grepl('mc.age == "adult"',consumer_log,fixed=TRUE)))
earlier <- rbind(earlier,data.table(test="adult",path=c(
       "investigations/temporal_order/code/summit_profiles.py",
       "investigations/ub_composition/code/figure_main.py")))
comparison <- merge(unique(earlier)[,then:=TRUE],unique(current[,.(test,path)])[,now:=TRUE],
                    by=c("test","path"),all=TRUE)
comparison[is.na(then),then:=FALSE]
comparison[is.na(now),now:=FALSE]
print(comparison[,.(earlier=sum(then),current=sum(now),unchanged=sum(now & then)),by=test])
print(comparison[now!=then])
write_precise(comparison,file.path(d,"92f4.tsv"))
# Locate the two temporal and plotting filters independently of line number.
sources <- c("investigations/temporal_order/code/summit_profiles.py",
             "investigations/ub_composition/code/figure_main.py")
selection <- lapply(sources,function(f) readLines(file.path("..",f)))
stopifnot(any(grepl('L.age == "adult"',selection[[1]],fixed=TRUE)),
          any(grepl('mc.age == "adult"',selection[[2]],fixed=TRUE)))
# Record metadata drift separately from changes in the scientific tests.
log <- readLines(file.path(j,"scope_and_state.log"))
before <- strsplit(trimws(grep("^[-r].* /data2/",log,value=TRUE))," +")
metadata <- rbindlist(lapply(before,function(x) data.table(path=sub("^/data2/codex/research/","",tail(x,1)),
                       old_bytes=as.numeric(x[5]),old_utc=paste(x[6],x[7]))))
info <- file.info(file.path("..",metadata$path))
metadata[,`:=`(current_bytes=info$size,current_utc=format(info$mtime,tz="UTC",format="%Y-%m-%d %H:%M:%OS6"))]
write_precise(metadata,file.path(d,"92f4_snapshot.tsv"))
cat("Saved",nrow(current),"source locations and",nrow(metadata),"metadata comparisons\n")
