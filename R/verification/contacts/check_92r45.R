# Rscript verification/contacts/check_92r45.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/read_scope"
m <- "../reviews/opus_audit/coverage_matrix"
a <- readLines(file.path(m,"logs/scope_checks.log"))
b <- readLines(file.path(m,"logs/scope_checks_2.log"))
w <- readLines(file.path(m,"verify/logs/matrix_scan_wide.log"))
# A decoder diagnostic from stderr was appended after the final TRUE
# on one archived record. Strip only that diagnostic, preserving the label.
w <- sub("\\[bwOpen\\].*$","",w)
design <- readLines(file.path(m,"verify/logs/mecp2_design.log"))
read <- function(name) fread(file.path(p,paste0(name,".tsv")))
lines <- function(pat,x) strsplit(grep(pat,x,value=TRUE),"\t")
value <- function(x) sub("^[^=]+=","",x)
ni <- function(x) as.integer(value(x))
sheets <- lines("^SHEET\t",a)
expected <- rbindlist(lapply(sheets,function(v) data.table(file=v[2],rows=ni(v[3]),bam_on_EC2=ni(v[5]),
                                      peaks_on_EC2=ni(v[6]))))
checks <- list(check_columns(read("sheets"),expected,"sheet depths",keys="file"))
classes <- rbindlist(lapply(sheets,function(v) {
    fields <- strsplit(gsub("[{}']","",value(v[4])),", ")[[1L]]
    data.table(file=v[2],condition=sub(": .*","",fields),N=as.integer(sub(".*: ","",fields)))
}))
checks$conditions <- check_columns(read("conditions"),classes,"sheet groups",keys=c("file","condition"))
lanes <- rbindlist(lapply(lines("^P12SHEET",b),function(v)
        data.table(sample=v[2],bam=value(v[3]),peaks=value(v[4]),bam_run=value(v[5]),peak_run=value(v[6]))))
lanes[peak_run=="None",peak_run:=NA_character_]
checks$lanes <- check_columns(read("p12_sources"),lanes,"P12 file choices",keys="sample")
declared <- rbindlist(lapply(lines("^MECP2_(COUNTS|SHEET)",b),function(v) {
    ids <- strsplit(v[4],",",fixed=TRUE)[[1]]
    stopifnot(length(ids)==ni(v[3]))
    data.table(file=v[2],source=if (v[1]=="MECP2_COUNTS") "counts" else "sheet",
               column=seq_along(ids),sample=ids)
}))
checks$gst <- check_columns(read("mecp2_samples"),declared,"GST samples",keys=c("file","column"))
v <- lines("^MECP2_SUMMARY",b)[[1L]]
checks$summary <- check_columns(read("mecp2_summary"),data.table(file=v[2],summary=v[3]),"GST reported summary")
begins <- grep("^FILE ",design)
record <- rbindlist(lapply(seq_along(begins),function(i) {
    d <- trimws(design[findInterval(seq_along(design),begins)==i])
    fields <- function(pattern) sub(pattern,"",grep(pattern,d,value=TRUE))
    method <- fields("^DESeq2 norm: ")
    data.table(stage=c("P12","P13")[i],file=strsplit(d[1]," ")[[1]][2],kind="DBA",
        fields=fields("^top-level fields: "),design=fields("^design: "),contrast=fields("^contrast 1 fields: "),
        first="mut",second="ctrl",normalization=fields("^norm fields: "),
        method_fields=trimws(sub("lib.method: .*","",method)),library_method="full",normalization_method="lib",
        minimum=as.numeric(fields("^minOverlap: ")),config_design=TRUE)
}))
checks$objects <- check_columns(read("mecp2_design"),record,"two saved designs",keys="stage")
ids <- rbindlist(lapply(seq_along(begins),function(i) {
    labels <- c("ID","Condition","Replicate","Treatment")
    d <- trimws(design[findInterval(seq_along(design),begins)==i])
    fields <- lapply(labels,function(label) {
        line <- grep(paste0("^",label," : "),d,value=TRUE)
        sub(paste0("^",label," : "),"",line)
    })
    current <- fread(file.path(p,"mecp2_columns.tsv"),colClasses="character",na.strings=NULL)[stage==c("P12","P13")[i]]
    for (k in seq_along(labels)) stopifnot(paste(current[[labels[k]]],collapse=",")==fields[[k]])
    data.table(stage=c("P12","P13")[i],samples=nrow(current))
}))
checks$labels <- check_columns(ids,data.table(stage=c("P12","P13"),samples=c(4L,10L)),"GST column checks")
tracks <- read("track_checks")
normal <- tracks[ending=="",.(sample,size=bytes)]
extra <- tracks[ending=="-ab",.(sample,ab_size=bytes,byte_identical=same_as_original,ab_readable=opens)]
expected <- rbindlist(lapply(lines("^TRACK\t(Ctrl|Mut)[1-6]\t",a),function(x)
             data.table(sample=x[2],size=ni(x[3]),ab_size=ni(x[4]),byte_identical=as.logical(value(x[5])),
                        ab_readable=as.logical(value(x[6])))))
checks$identical <- check_columns(merge(normal,extra,by="sample"),expected,"track copies",keys="sample")
stopifnot(tracks[ending=="ab",same_as_original])
small <- rbindlist(lapply(lines("^TRACK",w),function(v)
             data.table(file=v[2],bytes=ni(v[3]),opens=as.logical(value(v[4])))))
checks$ctrl <- check_columns(tracks[sample=="Ctrl5"],small,"control 5 copies",keys="file")
x <- read("matrix_headers")
y <- read("matrix_columns")
earlier <- rbindlist(lapply(lines("^MATRIX_FLAG",b),function(v) data.table(file=v[2],labels=v[3])))
checks$subset <- check_columns(y[earlier_flag==TRUE,.(labels=paste(label,collapse=",")),by=file],
                            earlier,"suffixes and earlier search",keys="file")
wide <- rbindlist(lapply(lines("^CTRL5_LABEL",w),function(v) data.table(file=v[2],labels=v[3],
                                                   matrix_name=as.logical(value(v[4])))))
fresh <- y[ctrl5==TRUE,.(labels=paste(label,collapse=",")),by=file]
fresh[x,on="file",matrix_name:=i.matrix_name]
checks$wide <- check_columns(fresh,wide,"all control 5 headers",keys="file")
checks$matrix <- check_columns(read("matrix_counts"),data.table(matrix_name=TRUE,n=127L,deepTools=127L,ub=17L,
                 flagged=7L,ending_ab=7L,ctrl5=88L),"matrix totals")
write_comparisons(checks,"92r45.tsv")
