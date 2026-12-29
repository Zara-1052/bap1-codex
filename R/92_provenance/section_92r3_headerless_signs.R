# 92_provenance/section_92r3_headerless_signs.R
# Which direction does a positive Fold indicate in an unlabelled DiffBind export?
# Unit  one significant test intersecting a labelled full-width gain or loss
# Inputs  92r2 report rows and the original full-width peak files
# Outputs  92_provenance/tables/read_scope/{sign_hits,sign_table,p12_disagreements}.tsv[.gz]
# Working directory  research/R. Rscript 92_provenance/section_92r3_headerless_signs.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/intervals.R")
source("shared/precision.R")
out <- "92_provenance/tables/read_scope"
reports <- fread(file.path(out,"counts.tsv"))
bed <- fread(file.path(out,"bed_totals.tsv"))
spec <- data.table(label=c("K119ub_v2","K119ub_original","K27me3_adult401",
                "K27ac_adult401","K27me3_P12_CT401","K119ub_v3"),
    panel=c("H2AK119ub_adult_v2","H2AK119ub_adult_original","H3K27me3_adult",
            "H3K27ac_adult","K27me3_P12_08052025_CT","H2AK119ub_adult_v3"),
    peak=c("K119ub","K119ub","K27me3","K27ac","P12_H3K27me3","K119ub"))
spec[,historical:=label!="K119ub_v3"]
key <- c("chrom","start","end")
read_calls <- function(id) readRDS(file.path(out,"reports",paste0(id,".rds")))
intervals <- function(name,sign) {
    f <- paste0(name,"_fullpeak_",sign,".bed")
    path <- bed[file==f,path]
    stopifnot(length(path)==1L)
    fread(path,header=FALSE,select=1:3,col.names=key)
}

# 92r3.1  Anchor the full-peak sign from the headed P12 comparison --------
# The complete P12 table has one more positive row than the full-width
# list. Compare both directions by exact key, preserving unmatched rows.
p12 <- reports[basename(path)=="261031_P12_K27me3_fullpeak_diffbind_results.txt"]
stopifnot(nrow(p12)==1L,p12$groups=="Conc_mut|Conc_ctrl")
reported <- read_calls(p12$id)
pub <- rbindlist(lapply(c("up","down"),function(sign)
        intervals("P12_H3K27me3",sign)[,direction:=sign]))
sig <- reported[call %in% c("positive","nonpositive"),
           .(chrom,start,end,direction=ifelse(Fold>0,"up","down"))]
both <- c(key,"direction")
missing <- rbindlist(list(table_only=fsetdiff(sig,pub),bed_only=fsetdiff(pub,sig)),idcol="side")
print(missing)
write_precise(missing,file.path(out,"p12_disagreements.tsv"))

# 92r3.2  Preserve the earlier raw intersection and convert both starts ----
# The archived verifier sent the two coordinate sets to the BED reader
# unchanged. A one-based inclusive width of 401 bases and the workbook
# check in 31a justify restoring the first base on both sides.
compare_set <- function(info) {
    match <- reports[panel==info$panel]
    if (!nrow(match)) match <- reports[basename(path)==paste0(info$panel,"_diffbind_results.txt")]
    stopifnot(nrow(match)==1L)
    x <- read_calls(match$id)[call %in% c("positive","nonpositive")]
    if (any(x$width!=x$end-x$start+1L)) {
        print(x[width!=end-start+1L][1]); stop("Non-inclusive coordinate width")
    }
    hits <- x[,.(chrom,start,end,source_row,Fold,FDR,direction=ifelse(Fold>0,"pos","neg"))]
    for (sign in c("up","down")) {
        y <- intervals(info$peak,sign)
        known <- overlaps_bed(x,y)
        corrected <- overlaps_bed(x[,.(chrom,start=start-1L,end)],y[,.(chrom,start=start-1L,end)])
        hits[,(paste0(sign,"_original")):=known]
        hits[,(paste0(sign,"_workbook")):=corrected]
    }
    hits[,`:=`(label=info$label,group_header=match$groups,historical=info$historical)]
    hits
}
first <- compare_set(spec[1L])
print(first[,.(sites=.N,overlap_up=sum(up_original),overlap_down=sum(down_original)),by=direction])
x <- rbindlist(c(list(first),lapply(2:nrow(spec),function(i) compare_set(spec[i]))))
summary <- x[,.(sites=.N,up=sum(up_original),down=sum(down_original),
         adjusted_up=sum(up_workbook),adjusted_down=sum(down_workbook),
         changed=sum(up_original!=up_workbook | down_original!=down_workbook)),
         by=.(label,historical,direction)]
print(summary)
write_precise(x,file.path(out,"sign_hits.tsv.gz"))
write_precise(summary,file.path(out,"sign_table.tsv"))
cat("Saved five prior comparisons and the extra v3 sign probe in",out,"\n")
