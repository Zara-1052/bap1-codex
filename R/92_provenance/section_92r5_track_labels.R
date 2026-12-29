# 92_provenance/section_92r5_track_labels.R
# Could an incomplete track have contributed to the H2AK119ub heatmaps?
# Unit  laboratory BigWig and every compressed signal matrix header
# Inputs  both genomewide_plots directories and numbered track copies
# Outputs  92_provenance/tables/read_scope/{track_checks,matrix_headers,
#          matrix_columns,matrix_counts}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92r5_track_labels.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
out <- "92_provenance/tables/read_scope"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
roots <- c("/data/rs_256/genomewide_plots","/data2/rs_256/genomewide_plots")
bw <- reticulate::import("pyBigWig",convert=FALSE)

# 92r5.1  Compare the catalogue copies with and without the hyphen --------
grid <- CJ(genotype=c("Ctrl","Mut"),number=1:6,ending=c("","-ab"))
grid <- rbind(grid,data.table(genotype="Ctrl",number=5L,ending="ab"))
grid[,sample:=paste0(genotype,number)]
grid[,file:=paste0("H2AK119ub",sample,ending,".bw")]
grid[,path:=file.path(roots[1],file)]
stopifnot(all(file.exists(grid$path)))
open_track <- function(path) tryCatch({
    header <- bw$open(path)
    on.exit(header$close())
    length(reticulate::py_to_r(header$chroms()))>0L
},error=function(e) {cat(basename(path),conditionMessage(e),"\n"); FALSE})
grid[,`:=`(bytes=file.size(path),sha256=vapply(path,function(f) digest::digest(file=f,algo="sha256"),character(1)),
          opens=vapply(path,open_track,logical(1)))]
grid[,same_as_original:=sha256==sha256[ending==""],by=sample]
print(grid[sample=="Ctrl5",.(file,bytes,opens,same_as_original)])
write_precise(grid,file.path(out,"track_checks.tsv"))

# 92r5.2  Read every compressed header, not just matrix_ filenames ---------
# A label is evidence about a name used by a program. It cannot reveal
# whether a file was intact at the time the archived matrix was made.
paths <- unlist(lapply(roots,list.files,pattern="[.]gz$",recursive=TRUE,full.names=TRUE,all.files=TRUE))
read_header <- function(path) {
    input <- gzfile(path,"rt")
    on.exit(close(input))
    text <- tryCatch(readLines(input,n=1L,warn=FALSE),error=function(e) character())
    matrix_header <- length(text)==1L && startsWith(text,"@{")
    labels <- if (matrix_header) jsonlite::fromJSON(substring(text,2L))$sample_labels else character()
    columns <- if (length(labels)) data.table(file=path,column=seq_along(labels),label=labels) else NULL
    name <- startsWith(basename(path),"matrix_")
    list(file=data.table(file=path,matrix_name=name,matrix_header,samples=length(labels)),columns=columns)
}
observed <- lapply(paths,read_header)
files <- rbindlist(lapply(observed,"[[","file"))
columns <- rbindlist(lapply(observed,"[[","columns"))
columns[,`:=`(ub=grepl("H2AK119ub",label,ignore.case=TRUE),
     earlier_flag=grepl("-ab|badagreement",label) | endsWith(label,"ab"),
     suffix=endsWith(label,"ab"),ctrl5=grepl("ctrl5",gsub("[-_]","",tolower(label)),fixed=TRUE))]
flags <- columns[,.(ub=any(ub),earlier_flag=any(earlier_flag),suffix=any(suffix),ctrl5=any(ctrl5),
                  ctrl5_ab=any(ctrl5 & suffix),exact_hyphenated=any(label=="H2AK119ubCtrl5-ab")),by=file]
files <- merge(files,flags,by="file",all.x=TRUE)
counts <- files[,.(n=.N,deepTools=sum(matrix_header),ub=sum(ub,na.rm=TRUE),
         flagged=sum(earlier_flag,na.rm=TRUE),ending_ab=sum(suffix,na.rm=TRUE),
         ctrl5=sum(ctrl5,na.rm=TRUE),ctrl5_ab=sum(ctrl5_ab,na.rm=TRUE),
         exact=sum(exact_hyphenated,na.rm=TRUE)),by=matrix_name]
print(counts)
print(columns[ctrl5 & suffix,.(file,column,label)])
write_precise(files,file.path(out,"matrix_headers.tsv"))
write_precise(columns,file.path(out,"matrix_columns.tsv"))
write_precise(counts,file.path(out,"matrix_counts.tsv"))
cat("Saved track and sample-label checks in",out,"\n")
