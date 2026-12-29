# 91_alignment/section_91k3_diffbind.R
# Does the complete DiffBind run confirm the read-count and duplicate effects?
# Unit  consensus interval across a native P12 H2AK119ub or RING1B analysis
# Inputs  laboratory sheets, peaks and BAMs and 91k2 deduplicated RING1B BAMs
# Outputs  91_alignment/tables/diffbind/ including all assigned sites, counts,
#          library sizes, normalization factors, contrasts and FDRs
# Working directory  research/R. Rscript 91_alignment/section_91k3_diffbind.R
# Use diffbind R and a private TMPDIR on EC2.

suppressPackageStartupMessages({library(DiffBind);library(BiocParallel);library(data.table)})
register(SerialParam())
setDTthreads(1L)
source("shared/precision.R")
root <- "/data2/rs_256/workdir/DPA/samplesheets"
out <- "91_alignment/tables/diffbind"
replacement <- Sys.getenv("AUDIT_DEDUP_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"ring_dedup"))
focus <- Sys.getenv("AUDIT_NATIVE_TESTS","")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cat("DiffBind",as.character(packageVersion("DiffBind")),"DESeq2",as.character(packageVersion("DESeq2")),"\n")

# 91k3.1  Vary one input at a time relative to each archived sheet -----------
# TRUE invokes the internal counter with the default fragment extension.
# FALSE uses the paired overlap path. In both settings use the original
# peak sets to define consensus. Recount the whole set before filtering.
plan <- data.table(assay=c(rep("p12",3),rep("ring1b",4)),
           summits=c(TRUE,TRUE,FALSE,TRUE,FALSE,TRUE,FALSE),
           quality=c(15L,0L,15L,15L,15L,15L,15L),dedup=c(rep(FALSE,5),TRUE,TRUE))
plan[,test:=paste0(assay,"_sum",summits,"_q",quality,ifelse(dedup,"_dedup",""))]
plan[,sheet:=file.path(root,ifelse(assay=="p12","P12_K119ubsamples_instance.csv","Ring1B_instance_3rep.csv"))]
if (nzchar(focus)) {
    ids <- strsplit(focus,",",fixed=TRUE)[[1]]
    stopifnot(all(ids %in% plan$test))
    plan <- plan[match(ids,test)]
}
print(plan[,.(test,summits,quality,dedup)])

# 91k3.2  Measure, normalize and test mutant versus control -----------------
# Two members per group are required for a contrast. Preserve package
# consensus and blacklist behavior. The condition coefficient is the
# genotype contrast, with no additional pairing covariates.
run_sheet <- function(row) {
    sheet <- read.csv(row$sheet,fileEncoding="UTF-8-BOM",check.names=FALSE,stringsAsFactors=FALSE)
    if (row$dedup) sheet$bamReads <- file.path(replacement,basename(sheet$bamReads))
    stopifnot(all(file.exists(sheet$bamReads)),all(file.exists(sheet$Peaks)),
             all(file.exists(paste0(sheet$bamReads,".bai"))))
    prefix <- file.path(out,row$test)
    write_precise(sheet,paste0(prefix,"_samples.tsv"))
    db <- dba(sampleSheet=sheet)
    db$config$RunParallel <- FALSE
    db <- dba.count(db,summits=row$summits,mapQCth=row$quality,bParallel=FALSE)
    sizes <- data.table(library=as.character(db$class[DBA_ID,]),records=as.numeric(db$class[DBA_READS,]))
    print(sizes)
    db <- dba.contrast(db,categories=DBA_CONDITION,minMembers=2)
    db <- dba.analyze(db,bParallel=FALSE)
    design <- dba.show(db,bContrasts=TRUE)
    print(design)
    norm <- dba.normalize(db,bRetrieve=TRUE)
    saveRDS(norm,paste0(prefix,"_normalization.rds"))
    writeLines(capture.output(str(norm)),paste0(prefix,"_normalization.txt"))
    write_precise(sizes,paste0(prefix,"_sizes.tsv"))
    write_precise(as.data.frame(design),paste0(prefix,"_contrast.tsv"))
    report <- as.data.table(as.data.frame(dba.report(db,contrast=1,th=1)))
    peak_counts <- dba.peakset(db,bRetrieve=TRUE,score=DBA_SCORE_READS,DataType=DBA_DATA_FRAME)
    write_precise(peak_counts,paste0(prefix,"_raw.tsv.gz"))
    report[,direction:=ifelse(FDR<.05,sign(Fold),0)]
    write_precise(report,paste0(prefix,"_report.tsv.gz"))
    cat(row$test,nrow(report),"sites",nrow(peak_counts),"count rows,",
        sum(report$direction>0),"gains and",sum(report$direction<0),"losses\n")
}
for (i in seq_len(nrow(plan))) {
    cat(format(Sys.time()),"measuring",plan$test[i],"\n")
    run_sheet(plan[i])
    invisible(gc(FALSE))
}
cat("Saved",nrow(plan),"native comparisons under",out,"\n")
