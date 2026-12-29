# Rscript verification/contacts/check_92q1.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/markers"
ref <- "../reviews/opus_audit/provenance/logs"
x <- fread(file.path(p,"footprints.tsv"))
q <- fread(file.path(p,"profile.tsv"))
w <- fread(file.path(p,"profile_tops.tsv"))
logs <- readLines(file.path(ref,"transgene_screen.log"))
expected <- fread(text=paste(logs[-(1:2)],collapse="\n"))
precise <- function(values,n) as.numeric(sprintf(paste0("%.",n,"g"),values))
fixed <- function(values,n) as.numeric(sprintf(paste0("%.",n,"f"),values))
checks <- list(check_columns(x[,.(track,footprint_density=precise(footprint_density,4),
              local_background_density=precise(local_background_density,4),
              footprint_ratio=fixed(footprint_ratio,2))],expected,"64-track screen",keys="track"))
# The log stops after 24 printed rows of a 60-bin profile. Check all
# available rows plus the four reported maxima across the full span.
logs <- readLines(file.path(ref,"atoh1_profile.log"),warn=FALSE)
rows <- which(grepl("^bin_start",logs)):length(logs)
obs <- fread(text=paste(logs[rows],collapse="\n"))
setnames(obs,"bin_start","start")
observed <- melt(obs,id.vars="start",variable.name="file",variable.factor=FALSE)
# Disambiguate H3K27me3ctrl1.bw, a filename present in both directories.
x[,file:=basename(track)]
unique_tracks <- x[!startsWith(id,"earlier_H3K27me3") & file %in% observed$file]
stopifnot(!anyDuplicated(unique_tracks$file))
profile <- merge(q,unique_tracks[,.(id,file)],by="id")
checks$profile <- check_columns(profile[start %in% observed$start,.(file,start,value=fixed(ratio,2))],
                    observed,"archived 500 bp cells",keys=c("file","start"))
headers <- grep("window/flank",logs,value=TRUE)
top <- rbindlist(lapply(headers,function(h) {
    f <- sub(" .*","",h)
    s <- sub(".*window/flank=","",h)
    num <- as.numeric(regmatches(s,gregexpr("[0-9]+[.]?[0-9]*",s))[[1]])
    # Literal 500 in max500bp is not a value.
    stopifnot(length(num)==11L,num[2]==500L)
    data.table(file=f,window_ratio=num[1],max_bin=num[3],rank=1:4,start=num[c(4,6,8,10)],
                  ratio=num[c(5,7,9,11)])
}))
a <- merge(unique_tracks,w,by="id")
checks$peaks <- check_columns(a[,.(file,rank,start,window_ratio=fixed(window_ratio,2),
                       max_bin=fixed(max_bin,2),ratio=fixed(ratio,1))],top,"four highest profile windows",keys=c("file","rank"))
write_comparisons(checks,"92q1.tsv")
