# Rscript verification/rna/check_94n11.R with diffbind 3.16.0 from research/R.
source("verification/rna/scale_checks.R")
script <- file.path(validation,"code/diffbind_default.R")
stopifnot(!any(grepl("unlink[(]|system[(]|write[.]|file.remove|saveRDS",readLines(script))))
recalled <- capture.output(source(script,local=new.env(parent=globalenv())))
record <- readLines(file.path(validation,"logs/diffbind_default.log"))
# The launcher appended one final blank line.
stopifnot(tail(record,1L)=="")
raw <- list(log=part4("complete default log",recalled,head(record,-1L)))
captured <- readRDS(file.path(tables,"call_defaults.rds"))
previous <- readRDS("24_scale/tables/diffbind/defaults.rds")
keys <- names(captured$normalize)
stopifnot(identical(captured$normalize,previous$normalize[keys]))
raw$constants <- part4("package constants",unname(captured$constants),
             unname(previous$constants[c("default","library","lib_default","full","DESeq2","edgeR")]))
rows <- read_scale("package_rules.tsv")
logged <- grep("^ *[0-9]+: ",record,value=TRUE)
n <- as.integer(sub(":.*","",logged))
ref <- sub("^ *[0-9]+: ","",logged)
raw$details <- part4("normalization branch lines",rows$code[match(n,rows$line)],ref)
programs <- read_scale("lab_programs.tsv")
calls <- read_scale("lab_calls.tsv")
log <- readLines(file.path(validation,"logs/diffbind_checks.log"))
paths <- grep("^/.*[.]R$",log,value=TRUE)
raw$paths <- part4("stored scripts",sort(programs$path),sort(paths))
raw$calls <- part4("all logged calls",sort(paste(calls$path,calls$line,calls$text,sep=":")),
                  sort(grep("^/.*[.]R:[0-9]+:",log,value=TRUE)))
raw$used <- part4("normalization exceptions",basename(programs$path[programs$normalization>0]),
                          "diffbind_peaklist_edgeR.R")
vignette <- read_scale("vignette_lines.tsv")
docs <- grep("^[0-9]{4}:",log,value=TRUE)
raw$vignette <- part4("documented defaults",vignette$text[match(as.integer(sub(":.*","",docs)),vignette$line)],
                              sub("^[0-9]+:","",docs))
text <- readLines(system.file("doc/DiffBind.Rnw",package="DiffBind"),warn=FALSE)
original <- readLines(file.path(study,"logs/diffbind_vignette.log"))[-1L]
raw$quotes <- part4("all reported vignette lines present",original %in% text,rep(TRUE,length(original)))
scale_summary(raw,"11")
