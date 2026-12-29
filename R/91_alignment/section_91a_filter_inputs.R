# 91_alignment/section_91a_filter_inputs.R
# Which libraries, genomic sites and pairs were used to compare read filters?
# Unit  a public fragment archive, laboratory BAM or DiffBind test interval
# Inputs  20a metadata, current lab sample sheets, counts, reports and full peaks
# Outputs  91_alignment/tables/{libraries,alignments,model_columns}.tsv and sites/
# Working directory  research/R. Rscript 91_alignment/section_91a_filter_inputs.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
retained <- "/data2/codex/work/retained"
dpa <- "/data2/rs_256/workdir/DPA"
sheets <- file.path(dpa,"samplesheets")
fullpeak <- "/data2/codex/repos/early-modality/data/PI/adult"
out <- "91_alignment/tables"
sites <- file.path(out,"sites")
dir.create(sites,recursive=TRUE,showWarnings=FALSE)
run_folders <- c(mecp2_adult="MeCP2/260806_MeCP2_adult_filtered_final",
                 ring1b_3rep="fin_forfigures/260929_adult_Ring1B_3rep",
                 p12ub_250823="early/250823_Bap1_early_K119ub")
runs <- data.table(run=names(run_folders),stem=file.path(dpa,run_folders,basename(run_folders)))
write_precise(runs,file.path(out,"runs.tsv"))

# 91a.1  Public libraries pair by collection date -------------------------
# The realignment tables retain pair-minimum MAPQ, so we cannot recover
# individual mate scores. A missing table must not count as zero signal.
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character")
marks <- "^(H2AK119ubLate|H3K27acLate|H3K27me1Late|H3K4me3|H3K27me3Late)"
screen <- public[grepl(marks,public_name),.(lib=public_name,accession=run_accession,pair=collection_date)]
screen[,mark:=sub(paste0(marks,".*"),"\\1",lib)]
screen[,genotype:=ifelse(grepl("Mut",lib),"mut","ctrl")]
folders <- file.path(retained,c("fragments","opus/fragments_me3_adult"))
choices <- rbindlist(lapply(folders,function(folder) {
    x <- copy(screen)
    x[,path:=file.path(folder,paste0(accession,".parquet"))]
    x[,present:=file.exists(path)]
}))
ready <- choices[present==TRUE,.(lib,mark,genotype,pair,kind="public",path)]
ready <- ready[order(match(ready$lib,screen$lib))]
missing <- screen[!ready,on="lib"]
if (nrow(missing)) print(missing)
stopifnot(!anyDuplicated(ready$lib))
write_precise(choices,file.path(out,"public_files.tsv"))

# 91a.2  Keep same-date labels separate from sheet replicate numbers -------
# MeCP2-GST classes use both run and replicate. DiffBind models below
# use the sheet's numeric replicate. The 260430 RING1B pair enters only
# the class analysis here. The disputed interpretation of two 260810
# labels was withdrawn. Their identities remain as recorded by the lab.
gst <- fread(file.path(sheets,"MeCP2_adult_Fall2025.csv"))
early <- fread(file.path(sheets,"P12_K119ubsamples_instance.csv"))
ring <- fread(file.path(sheets,"Ring1B_instance.csv"))
ring[,date:=sub("^sorted_([0-9]{6})_.*","\\1",basename(bamReads))]
ring[,index:=as.integer(sub(".*_index_([0-9]+)_.*","\\1",basename(bamReads)))]
ring[,lib:=paste("RING1B",date,index,Condition,sep="_")]
ring[,pair:=paste0(date,"_p",ifelse(date=="260430",1L,(index+1L)%/%2L))]
gst[,lib:=paste0("MeCP2adult_",SampleID)]
gst[,pair:=paste0(substr(basename(bamReads),1,6),"_rep",Replicate)]
early[,lib:=paste0("P12ub_",SampleID)]
early[,pair:=paste0("rep",Replicate)]
lab_row <- function(x,assay) x[,.(lib,mark=assay,genotype=Condition,pair,kind="lab",path=bamReads)]
lab <- rbind(lab_row(gst,"MeCP2GST_adult"),lab_row(ring,"RING1B_adult"),lab_row(early,"H2AK119ub_P12"))
libraries <- rbind(ready,lab)
libraries[,bytes:=file.size(path)]
if (anyNA(libraries$bytes)) {print(libraries[is.na(bytes)]);stop("Unresolved library")}
stopifnot(!anyDuplicated(libraries$lib),!anyDuplicated(libraries$path))
print(libraries[,.(libraries=.N,pairs=uniqueN(pair)),by=.(mark,kind,genotype)])
write_precise(libraries,file.path(out,"libraries.tsv"))

# The parallel audit of read-1 orientation includes two more P12 marks.
# Link by BAM path to the 20a sample IDs, with no inferred name matches.
local <- fread("20_fragments/tables/local_bams.tsv")
extra <- local[stage=="P12" & assay %in% c("H3K27ac","H3K27me3"),
            .(lib=sample,mark=assay,genotype=gt,pair=as.character(collection),kind="lab",path=bam)]
alignments <- rbind(lab,extra)
alignments[local,on=.(path=bam),sample:=i.sample]
alignments[,opus:=ifelse(mark=="RING1B_adult",lib,sample)]
alignments[,bytes:=file.size(path)]
stopifnot(all(is.na(alignments$sample)==(alignments$mark=="MeCP2GST_adult")),!anyNA(alignments$bytes))
write_precise(alignments,file.path(out,"alignments.tsv"))

# 91a.3  Define the laboratory call for every eligible interval ------------
# DiffBind coordinates are one-based closed. Keep every normalized-count
# site including nonsignificant tests. BED coordinates below are different.
columns <- function(x,id) x[,.(run=id,column=SampleID,lib,kind="lab",condition=Condition,pair=as.character(Replicate))]
models <- rbind(columns(gst,"mecp2_adult"),columns(ring[date=="260810"],"ring1b_3rep"),
                columns(early,"p12ub_250823"),
                ready[mark=="H2AK119ubLate",.(run="adultub_fullpeak",column=lib,lib,kind,condition=genotype,pair)])
write_precise(models,file.path(out,"model_columns.tsv"))
for (i in seq_len(nrow(runs))) {
    id <- runs$run[i]
    normalized <- fread(paste0(runs$stem[i],"_normalized_counts.csv"))
    report <- fread(paste0(runs$stem[i],"_diffbind_results.txt"))
    stopifnot(all(models[run==id,column] %in% names(normalized)))
    base <- normalized[,.(site=.I-1L,chrom=seqnames,start,end)]
    estimates <- report[,.(chrom=seqnames,start,end,Fold,FDR)]
    key <- c("chrom","start","end")
    stopifnot(!anyDuplicated(base,by=key),!anyDuplicated(estimates,by=key))
    panel <- merge(base,estimates,by=key,all=TRUE)
    if (anyNA(panel$site)) {print(panel[is.na(site)][1]);stop("Report without normalized counts")}
    panel[,call:=fcase(FDR<.05 & Fold>0,"up",FDR<.05,"down",default="ns")]
    panel[,start0:=start-1L]
    setorder(panel,site)
    cat(id,"\n")
    print(panel[, .N,by=.(call,reported=!is.na(FDR))])
    write_precise(panel,file.path(sites,paste0(id,".tsv.gz")))
}

# 91a.4  The fourth comparison uses a BED union ---------------------------
# The adult H2AK119ub full peaks enter in lexical chromosome order.
# Keep the coordinates as supplied to this audit, with no expansion.
peak_set <- function(direction) {
    path <- file.path(fullpeak,paste0("K119ub_fullpeak_",direction,".bed"))
    x <- fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
    x[,call:=direction]
}
adult <- rbindlist(lapply(c("up","down","invariant"),peak_set))
setorder(adult,chrom,start)
stopifnot(!anyDuplicated(adult,by=c("chrom","start","end")))
adult[,`:=`(start0=start,site=.I-1L)]
print(adult[, .N,by=call])
write_precise(adult,file.path(sites,"adultub_fullpeak.tsv.gz"))
cat("Saved",nrow(alignments),"lab BAM identities and",nrow(models),"model columns in",out,"\n")
