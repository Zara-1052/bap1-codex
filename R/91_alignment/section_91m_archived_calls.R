# 91_alignment/section_91m_archived_calls.R
# Which laboratory analysis does each set of calls describe?
# Unit  one interval in one laboratory DiffBind export
# Inputs  three archived assay stems from 91a and three additional laboratory runs
# Outputs  91_alignment/tables/{archived_calls,archived_sites,archive_chr8}.tsv[.gz]
# Working directory  research/R. Rscript 91_alignment/section_91m_archived_calls.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "91_alignment/tables"
lab <- "/data2/rs_256/workdir/DPA"
alpha <- .05
additional <- data.table(
    folder=c("Milo","Milo","early"),
    id=c("261012_Milo_K119ub_ctrl_dev_diffbind","261011_Milo_H2AK119ub_ctrl_dev_diffbind",
         "261008_P12K119ub_originaldb"))
stems <- fread(file.path(out,"runs.tsv"))
stems <- rbind(stems,additional[,.(run=id,stem=file.path(lab,folder,id,id))])
stems[,path:=paste0(stem,"_diffbind_results.txt")]

# 91m.1  Read the contrast before interpreting the sign --------------------
# For genotype comparisons positive means mutant-enriched. The two Milo
# rows are developmental contrasts within controls, positive for later age.
# The earlier audit grouped a zero fold change with nonpositive changes.
read_export <- function(i) {
    d <- fread(stems$path[i])
    stopifnot(identical(names(d)[c(1,2,3,9,11)],c("seqnames","start","end","Fold","FDR")))
    d[,.(analysis=basename(stems$stem[i]),source_row=.I,chrom=seqnames,start,end,
         positive=names(d)[7],negative=names(d)[8],Fold,FDR)]
}
sites <- rbindlist(lapply(seq_len(nrow(stems)),read_export))
sites[,called:=!is.na(FDR) & FDR<alpha]
invalid <- sites[called & is.na(Fold)]
if (nrow(invalid)) { print(invalid[1]); stop("Missing direction on a called site") }
totals <- sites[,.(rows=.N,calls=sum(called),up=sum(called & Fold>0),
                   down=sum(called & Fold<=0),zero=sum(called & Fold==0),
                   unknown_q=sum(is.na(FDR))),by=.(analysis,positive,negative)]
print(totals)
write_precise(totals,file.path(out,"archived_calls.tsv"))
write_precise(sites,file.path(out,"archived_sites.tsv.gz"))

# 91m.2  Could a peak cross a boundary of the chr8 interval? -----------
# Keep the original strict test on the reported coordinates. Compare the
# full-containment check in 91j, which works with the converted BED start.
block <- sites[analysis==basename(stems[run=="mecp2_adult",stem]) &
                chrom=="chr8" & start<43000000L & end>30000000L]
block[,contained:=start-1L>=30000000L & end<=43000000L]
print(block[,.(sites=.N,calls=sum(called),up=sum(called & Fold>0)),by=contained])
print(block[contained==FALSE])
write_precise(block,file.path(out,"archive_chr8.tsv"))
cat("Saved",nrow(sites),"site records and",nrow(block),"chr8 overlaps under",out,"\n")
