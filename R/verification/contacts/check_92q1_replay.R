# Rscript verification/contacts/check_92q1_replay.R
# Recompute the missing suffix of the 500 bp log without treating
# the suffix as another surviving archival measurement. Compare all
# 64 profiles to the exact 92q1 implementation and check the 25 listed
# tracks separately. Differences in scalar summation over millions of
# bases allow 1e-10 absolute plus 1e-12 relative in the density ratio.
source("verification/contacts/compare.R")
source("shared/formats.R")
base <- "92_provenance/tables/markers"
ref <- "../reviews/opus_audit/provenance"
path <- file.path(ref,"code/atoh1_profile.py")
sha <- digest::digest(file=path,algo="sha256")
stopifnot(sha=="5a5ad4b83b0d6683fba0a1d50e99819eb0c0c524b68e9df9baf4b92c2524b014")
cat(path,sha,"\n")
tracks <- fread(file.path(base,"tracks.tsv"))
actual <- fread(file.path(base,"profile.tsv"))
archived <- readLines(file.path(ref,"logs/atoh1_profile.log"),warn=FALSE)
line <- which(startsWith(archived,"bin_start"))
names_in_log <- strsplit(archived[line],"\t")[[1]][-1L]
listed <- tracks[!startsWith(id,"earlier_H3K27me3") & file %in% names_in_log]
stopifnot(nrow(listed)==25L,!anyDuplicated(listed$file))
last <- as.integer(strsplit(tail(archived,1),"\t")[[1]][1])
print(tracks[duplicated(file) | duplicated(file,fromLast=TRUE),.(id,path)])

# Only change the precision of stdout in the isolated copy.
# Paths are passed in registry order, never joined on basename alone.
lines <- readLines(path)
format <- "{r[1][i]:.2f}"
stopifnot(sum(grepl(format,lines,fixed=TRUE))==1L)
copy <- file.path(tempdir(),"profile.py")
writeLines(sub(format,"{r[1][i]:.17g}",lines,fixed=TRUE),copy)
cat("Private reader",digest::digest(file=copy,algo="sha256"),"\n")
python <- Sys.getenv("RETICULATE_PYTHON")
cat(python,"-B -I",copy,"and all",nrow(tracks),"ordered paths from tracks.tsv\n")
replay <- system2(python,c("-B","-I",shQuote(c(copy,tracks$path))),stdout=TRUE)
stopifnot(is.null(attr(replay,"status")))
i <- which(startsWith(replay,"bin_start"))
stopifnot(identical(strsplit(replay[i],"\t")[[1]][-1L],tracks$file))
records <- fread(text=paste(replay[(i+1L):length(replay)],collapse="\n"),header=FALSE)
setnames(records,c("start",tracks$id))
restored <- melt(records,id.vars="start",variable.name="id",variable.factor=FALSE,value.name="ratio")
stopifnot(nrow(restored)==3840L)
restored[,source:=fcase(!id %in% listed$id,"additional tracks",start<=last,
                         "printed prefix",default="truncated suffix")]
write_precise(restored,"verification/contacts/rebuilt/92q1_full_profile.tsv.gz")
checks <- lapply(unique(restored$source),function(name) {
    x <- restored[source==name]
    observed <- actual[x,on=c("id","start"),nomatch=NULL]
    check_columns(observed,x,name,keys=c("id","start"),fields="ratio",
                  tolerance=1e-10,relative=1e-12)
})
print(restored[,.(tracks=uniqueN(id),bins=uniqueN(start),measurements=.N),by=source])
write_comparisons(checks,"rebuilt/92q1.tsv")
