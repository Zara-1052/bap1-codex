# Rscript verification/contacts/check_91l.R
source("verification/contacts/compare.R")
audit <- "../reviews/opus_audit/align_filters"
logs <- file.path(audit,"verify/logs")
out <- "91_alignment/tables"
a <- fread(file.path(out,"peak_recall_overlap.tsv"))
b <- fread(file.path(audit,"results/peak_recall_overlap.tsv"))
for (v in c("bp_jaccard","frac_setting_peaks_hit_ref","frac_ref_peaks_hit_setting"))
    set(a,j=v,value=round(a[[v]]*1e4)/1e4)
checks <- list(check_columns(a,b,"laboratory and F0 peak overlaps",keys=c("lib","caller","setting")))
records <- fread(file.path(out,"depth_strength.tsv"))
get <- function(name) readLines(file.path(logs,paste0(name,".log")))
scan <- strsplit(grep("^RESULT",get("macs2_depth_scan"),value=TRUE)," ")
ref <- rbindlist(lapply(scan,function(x) data.table(tag=x[2],fragments=as.numeric(x[4]),
       d=as.numeric(x[6]),lambda_bg=as.numeric(x[8]),peaks=as.numeric(x[10]),bp=as.numeric(x[12]))))
records[,lambda_bg:=round(lambda_bg,4)]
checks$depth <- check_columns(records[tag %in% ref$tag],ref,"awk depth series",keys="tag")
info <- c(get("macs2_depth_check"),get("macs2_depth_check_R85"))
ids <- grep("^RESULT",info)
ref <- rbindlist(lapply(ids,function(i) {
    fields <- strsplit(info[i]," ")[[1]]
    data.table(tag=paste0("S1_",fields[2]),fragments=as.numeric(sub(".*treatment: ","",info[i-1])),
                peaks=as.numeric(fields[4]),bp=as.numeric(fields[6]))
}))
checks$bam <- check_columns(records[tag %in% ref$tag],ref,"BAMPE depth",keys="tag")
info <- strsplit(grep("^RESULT",get("macs2_bedpe_replay"),value=TRUE)," ")
ref <- rbindlist(lapply(info,function(x) data.table(tag=x[2],peaks=as.numeric(x[4]),
                    bp=as.numeric(x[6]),all_lines=as.numeric(x[8]))))
checks$bed <- check_columns(records[tag %in% ref$tag],ref,"controlled BEDPE repeat",keys="tag")
strength <- strsplit(grep("^(aud_|S1_)",get("macs2_peak_strength"),value=TRUE),"\t")
ref <- rbindlist(lapply(strength,function(x) {
    y <- as.numeric(sub(".* ","",x[-1]))
    data.table(tag=x[1],all_lines=y[1],min_p=y[2],below3=y[3],from3=y[4],from3_5=y[5],weak_q=y[6])
}))
records[tag=="MeCP2adult_S1ctrl1_F0_macs2broad",tag:="aud_F0"]
records[tag=="MeCP2adult_S1ctrl1_Q10_macs2broad",tag:="aud_Q10"]
records[,min_p:=round(min_p,3)]
checks$weak <- check_columns(records[tag %in% ref$tag],ref,"all peak-strength bins",keys="tag")
stopifnot(records[tag=="aud_R10",fragments]==7192684,records[tag=="aud_F0",fragments]==8022909,
          records[tag=="aud_F0_sub7",fragments]==7192702)
lab <- fread(file.path(out,"lab_broad.tsv"))
lab[,`:=`(minimum=round(minimum,3),weak=round(weak,3))]
checks$lab <- check_columns(lab,data.table(columns=9L,peaks=c(56636,62422),primary=c(56493,62281),
                minimum=c(1.011,1.007),weak=c(.669,.570)),"broadPeak files")
red <- grep("Redundant rate of treatment:",get("inline_checks"),value=TRUE)
checks$rates <- check_columns(fread(file.path(out,"lab_redundancy.tsv")),
     data.table(file=sub(": .*","",red),rate=as.numeric(sub(".*: ","",red))),"library redundancy",keys="file")
labels <- c(aud_R10="aud_R10",aud_Q10="MeCP2adult_S1ctrl1_Q10_macs2broad",aud_F0="MeCP2adult_S1ctrl1_F0_macs2broad")
mean_sizes <- vapply(labels,function(f) {
    log <- readLines(file.path(out,"recall",paste0(f,".log")))
    value <- grep("mean fragment size is determined as",log,value=TRUE)
    as.numeric(sub(" bp.*","",sub(".*determined as ","",value)))
},numeric(1))
experiment <- records[match(names(labels),tag),.(tag,fragments,peaks,mean_size=mean_sizes)]
checks$random <- check_columns(experiment,data.table(tag=names(labels),fragments=c(7192684,7192684,8022909),
      peaks=c(88385L,107316L,55408L),mean_size=c(169.5,170.3,169.5)),"equal-depth controls",keys="tag")
write_comparisons(checks,"91l.tsv")
