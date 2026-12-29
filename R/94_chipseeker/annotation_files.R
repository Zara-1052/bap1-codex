# 94_chipseeker/annotation_files.R
# Every assay is indexed by release letter, label and original row.
# A uses a tested window. B uses a tested full peak with an attached
# summit window. T contains the four corresponding adult text exports.
source("shared/precision.R")
data.table::setDTthreads(1L)
folder <- Sys.getenv("BAP1_ANNOTATION","94_chipseeker")
inputs <- file.path(folder,"inputs")
table_dir <- file.path(folder,"tables")
region_dir <- file.path(folder,"regions")
annotation_dir <- file.path(folder,"annotation")
figure_dir <- file.path(folder,"figures")
for (path in c(inputs,table_dir,region_dir,annotation_dir,figure_dir))
   dir.create(path,recursive=TRUE,showWarnings=FALSE)
lab <- Sys.getenv("LAB_2","/data2/rs_256")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
workbooks <- file.path(lab,"hic/cool/paper/reference/diffbind/fullpeak_diffbind")
dpa <- file.path(lab,"workdir/DPA")
text_folder <- file.path(repos,"mariner_hi-c/peaks/diffbind")
later <- c("adult_H2AK119ub","adult_H3K27ac","adult_H3K27me3","adult_ATAC",
           "P12_H2AK119ub","P12_H3K27ac","P12_H3K27me3")
prior <- c(adult_H2AK119ub_v2="fin_forfigures/H2AK119ub_adult_BAP1_v2",
       adult_H2AK119ub_v3="fin_forfigures/H2AK119ub_adult_BAP1_v3",
       adult_H3K27ac="fin_forfigures/H3K27ac_adult_BAP1",
       adult_H3K27me3="fin_forfigures/H3K27me3_adult_BAP1",
       P12_H3K27ac_0805="early/K27ac_P12_08052025",P12_H3K27ac_0514="early/H3K27ac_early_BAP1",
       P12_H3K27me3_0805CT="early/K27me3_P12_08052025_CT",
       P12_H2AK119ub_0805="early/K119ub_P12_08052025")
text_stems <- setNames(c("K119ub","K27ac","K27me3","ATAC_allATAC"),later[1:4])
autosomes <- paste0("chr",1:19)
primary <- c(autosomes,"chrX")
chromosomes <- list("chr1-19,X"=primary,"chr1-19"=autosomes)
states <- c("up","down","invariant")
windows <- c(1000L,3000L)
threshold <- .05
regions <- c("lab_summit","summit_1to1","midpoint401","fullpeak")
source_file <- function(gen,label) {
  switch(gen,
    A=file.path(dpa,prior[[label]],paste0(basename(prior[[label]]),"_diffbind_results.txt")),
    B=file.path(workbooks,paste0(label,"_annotated.xlsx")),
    T=file.path(text_folder,paste0(text_stems[[label]],"_diffbind_results_summit_appended_ap.txt")))
}
input_path <- function(gen,label) file.path(inputs,paste0(gen,"_",label,".rds"))
read_assay <- function(gen,label) readRDS(input_path(gen,label))
read_summary <- function(name) read.delim(file.path(table_dir,name),check.names=FALSE,
                                          comment.char="",na.strings=c("NA",""))
signal_class <- function(d) ifelse(d$FDR<threshold,ifelse(d$Fold>0,"up","down"),"invariant")
peak_key <- function(x) sprintf("%s:%.0f-%.0f",x$Peak_Chr,x$Peak_Start,x$Peak_End)
window_key <- function(x) sprintf("%s:%.0f-%.0f",x$seqnames,x$start,x$end)
