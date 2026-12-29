# 92_provenance/section_92r2_report_denominators.R
# Is the fraction of losses measured among significant calls or every tested peak?
# Unit  original DiffBind row in one laboratory report with an explicit sign convention
# Inputs  complete DPA *_diffbind_results.txt collection, appended RING1B and MeCP2
#         reports, eight adult full-width reports and the early-modality BED labels
# Outputs  92_provenance/tables/read_scope/{reports/,counts,primary_reports,
#          full_width,bed_totals,bed_ratios}.tsv or per-report .rds
# Working directory  research/R. Rscript 92_provenance/section_92r2_report_denominators.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "92_provenance/tables/read_scope"
reports <- file.path(out,"reports")
dir.create(reports,recursive=TRUE,showWarnings=FALSE)
lab <- "/data2/rs_256/workdir/DPA"
repo <- "/data2/codex/repos/mariner_hi-c/peaks"
early <- "/data2/codex/repos/early-modality/data"
threshold <- .05
standard <- sort(list.files(lab,"_diffbind_results[.]txt$",recursive=TRUE,full.names=TRUE),method="radix")
standard <- standard[!startsWith(basename(standard),"._")]
reference <- c(file.path(lab,"fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep_diffbind_results_ap.txt"),
               file.path(repo,"mecp2/MeCP2_annotated.txt"))
whole <- list.files(file.path(repo,"diffbind"),"_summit_appended_ap(_crefiltered)?[.]txt$",full.names=TRUE)
files <- data.table(path=c(standard,reference,whole),family=rep(c("DPA","supplemental","fullpeak"),
                    c(length(standard),length(reference),length(whole))))
files[,id:=sprintf("report_%03d",.I)]
stopifnot(!anyDuplicated(files$path))

# 92r2.1  Choose candidate versions separately from the full scan ----------
# The original comparison selected the following fifteen reports. List
# the version name even when the full-width file has an appended summit.
requested <- c(H2AK119ub_adult_original="original/H2AK119ub_adult_BAP1",
        H2AK119ub_adult_v2="fin_forfigures/H2AK119ub_adult_BAP1_v2",
        H2AK119ub_adult_v3="fin_forfigures/H2AK119ub_adult_BAP1_v3",
        H3K27ac_adult="fin_forfigures/H3K27ac_adult_BAP1",
        H3K27me3_adult="fin_forfigures/H3K27me3_adult_BAP1",
        H3K4me3_adult_250bp="fin_forfigures/H3K4me3_adult_BAP1_250bp",
        RING1B_adult_3pair="fin_forfigures/260929_adult_Ring1B_3rep",
        MeCP2GST_adult_filtered_final_Aug="MeCP2/260806_MeCP2_adult_filtered_final",
        MeCP2GST_P12_2v2="MeCP2/MeCP2_P12_260528",MeCP2GST_P13_5v5="MeCP2/MeCP2_P13",
        MeCP2GST_ctrl_adult_vs_young="MeCP2/MeCP2_ctrl_adultvsyoung",
        MeCP2GST_mut_adult_vs_young="MeCP2/MeCP2_mut_adultvsyoung")
named <- setNames(file.path(lab,requested,paste0(basename(requested),"_diffbind_results.txt")),names(requested))
named["MeCP2GST_P13_5v5"] <- file.path(lab,"MeCP2/MeCP2_P13/MeCP2_P13_diffbind_diffbind_results.txt")
named["RING1B_adult_4pair"] <- file.path(lab,"fin_forfigures/260929_adult_Ring1B/Ring1B_adult_diffbind_results.txt")
named["RING1B_adult_3pair_ap"] <- reference[1L]
named["MeCP2GST_adult_annotated_Feb_used_by_biomodal"] <- reference[2L]
files[,panel:=names(named)[match(path,named)]]
off <- setdiff(named,files$path)
if (length(off)) {print(off); stop("Unmatched report")}
print(files[!is.na(panel),.(id,panel)])

# 92r2.2  Read column labels before interpreting a signed change ------------
# In 11-column unheaded reports Fold and FDR occupy positions 9 and 11.
# A headed file can instead contrast young and adult controls. Preserve
# the column order so that a positive value has an interpretable direction.
read_report <- function(record) {
    first <- strsplit(readLines(record$path,n=1L),"\t",fixed=TRUE)[[1L]]
    headed <- "FDR" %in% first
    if (headed) {
        selected <- if ("Peak_Chr" %in% first) c("Peak_Chr","Peak_Start","Peak_End") else c("seqnames","start","end")
        keep <- c(selected,"width","Fold","FDR",if ("Summit_Chr" %in% first) "Summit_Chr")
        x <- fread(record$path,select=keep,header=TRUE)
        setnames(x,selected,c("chrom","start","end"))
        group <- paste(grep("^Conc_",first,value=TRUE),collapse="|")
    } else {
        stopifnot(length(first)==11L)
        x <- fread(record$path,header=FALSE,select=c(1:4,9,11),col.names=c("chrom","start","end","width","Fold","FDR"))
        group <- "HEADERLESS"
    }
    x[,source_row:=.I+as.integer(headed)]
    x[,call:=fcase(is.na(FDR) | is.na(Fold),"missing",FDR>=threshold,"invariant",
                   Fold>0,"positive",default="nonpositive")]
    # An awk numeric conversion of an empty field or NA returns zero.
    # Show both decisions where this differs from the primary comparison.
    x[,legacy_significant:=is.na(FDR) | FDR<threshold]
    first_key <- if ("Summit_Chr" %in% names(x)) x$Summit_Chr else x$chrom
    saveRDS(x,file.path(reports,paste0(record$id,".rds")))
    target <- x$call %in% c("positive","nonpositive")
    up <- sum(x$call=="positive")
    down <- sum(x$call=="nonpositive")
    data.table(id=record$id,groups=group,rows=nrow(x),sig=sum(target),up,down,
             awk_sig=sum(x$legacy_significant),awk_up=sum(x$legacy_significant & x$Fold>0,na.rm=TRUE),
             missing=sum(x$call=="missing"),duplicate_keys=sum(duplicated(x,by=c("chrom","start","end"))),
             mean_width=mean(x$width),up_over_rows=up/nrow(x),down_over_rows=down/nrow(x),
             down_over_sig=down/max(1L,up+down),down_excluding_chrM=sum(x$call=="nonpositive" &
                       (is.na(first_key) | first_key!="chrM")),sha256=digest::digest(file=record$path,algo="sha256"))
}
first <- read_report(files[panel=="H2AK119ub_adult_v2"])
print(first)
all <- list(first)
for (i in which(files$id!=first$id)) {
    all[[length(all)+1L]] <- read_report(files[i])
    if (i%%10L==0L) cat(format(Sys.time()),i,"of",nrow(files),"reports\n")
}
summary <- merge(files,rbindlist(all),by="id")
print(summary[!is.na(panel),.(panel,rows,sig,up,down,groups)])
print(summary[missing>0 | awk_sig!=sig])
write_precise(summary,file.path(out,"counts.tsv"))
write_precise(summary[!is.na(panel)],file.path(out,"primary_reports.tsv"))
write_precise(summary[family=="fullpeak"],file.path(out,"full_width.tsv"))

# 92r2.3  The downstream BEDs have their own denominators -----------------
# No chromosome filter here. Count duplicates in the first three fields
# independently of the original line count. Compare the 31a test set.
bed_files <- c(Sys.glob(file.path(early,"PI/adult/K119ub_fullpeak_*.bed")),
               list.files(file.path(early,"fullpeak"),"[.]bed$",full.names=TRUE))
beds <- rbindlist(lapply(bed_files,function(path) {
    x <- fread(path,header=FALSE,select=1:3)
    data.table(file=basename(path),path,n=nrow(x),unique3=uniqueN(x))
}))
sets <- beds[,.(file,assay=sub("_fullpeak_.*","",file),
       label=sub("[.]bed$","",sub(".*_fullpeak_","",file)),n)]
ratios <- dcast(sets,assay~label,value.var="n")
ratios[,`:=`(loss_over_all=down/(up+down+invariant),loss_over_significant=down/(up+down))]
print(ratios)
write_precise(beds,file.path(out,"bed_totals.tsv"))
write_precise(ratios,file.path(out,"bed_ratios.tsv"))
cat("Saved",nrow(summary),"reports and",nrow(beds),"peak lists in",out,"\n")
