# Rscript verification/contacts/check_91b2.R
source("verification/contacts/compare.R")
audit <- "../reviews/opus_audit/align_filters"
out <- "91_alignment/tables"
qc <- fread(file.path(out,"s48_quality.tsv"))
checks <- list()
records <- readLines(file.path(audit,"logs/bam_idxstats.log"))
ref <- fread(text=paste(grep("mapped=",records,value=TRUE),collapse="\n"),sep="\t",header=FALSE)
ref <- ref[,.(path=V1,mapped=as.integer(sub("mapped=","",V2)),unmapped=as.integer(sub("unmapped=","",V3)))]
checks$totals <- check_columns(fread(file.path(out,"mapping_totals.tsv")),ref,"all original alignments",keys="path")
summary <- readLines(file.path(audit,"verify/logs/af4_s48_checks.log"))
check <- fread(text=paste(grep("reads_q15_any",summary,value=TRUE),collapse="\n"),header=FALSE)
ref <- check[,.(path=V1,q15_primary=as.integer(sub(".*=","",V2)),q15_proper=as.integer(sub(".*=","",V3)),
                any_floor=V5,proper_floor=V6)]
files <- fread(file.path(out,"alignments.tsv"))
qc[files,on="lib",path:=basename(i.path)]
checks$quality <- check_columns(qc,ref,"any or proper pairs",keys="path")
old <- grep("^@PG",summary,value=TRUE)
old <- old[!grepl("samtools view -H",old,fixed=TRUE)]
current <- read.delim(file.path(out,"s48_headers.tsv"),quote='"',stringsAsFactors=FALSE)
checks$programs <- check_columns(data.table(record=sort(substr(current$record,1,300))),data.table(record=sort(old)),
                                 "S47 and S48 program header excerpts")
write_comparisons(checks,"91b2.tsv")
