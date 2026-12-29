# 24_consumers/consumer_factors.R
# Genotype-specific scales for a library's total integrated intensity.
# A paired effect averages only collection dates with both genotypes.
source("shared/precision.R")
total_contrast <- function(x) {
  ctrl <- x[condition=="ctrl",autosomal_total]
  mut <- x[condition=="mut",autosomal_total]
  if (!length(ctrl) || !length(mut)) return(NULL)
  data.table(n_ctrl=length(ctrl),n_mut=length(mut),offset_log2=log2(mean(mut)/mean(ctrl)))
}
offsets_by_mark <- function(tracks) {
  lab <- copy(tracks[source=="h5"])
  lab[,pairkey:=ifelse(!is.na(date) & nzchar(date),date,batch)]
  by_batch <- lab[,total_contrast(.SD),by=.(stage,mark,role,pairkey)]
  by_pair <- by_batch[,.(pairkey="MEAN_of_paired",n_ctrl=.N,n_mut=.N,offset_log2=mean(offset_log2)),
                      by=.(stage,mark,role)]
  pooled <- lab[,total_contrast(.SD),by=.(stage,mark,role)]
  pooled[,pairkey:="ALL_pooled"]
  logs <- copy(lab)
  logs[,autosomal_total:=log2(autosomal_total)]
  unpaired <- logs[,.(pairkey="ALL_meanlog",n_ctrl=sum(condition=="ctrl"),
     n_mut=sum(condition=="mut"),offset_log2=mean(autosomal_total[condition=="mut"])-
        mean(autosomal_total[condition=="ctrl"])),by=.(stage,mark,role)][n_ctrl>0 & n_mut>0]
  merged <- copy(tracks[source=="bigwig"])
  merged[,base:=gsub("mut","ctrl",gsub("Mut","Ctrl",track,fixed=TRUE),fixed=TRUE)]
  merged[,control:=autosomal_total[match(base,track)]]
  extra <- merged[track!=base & !is.na(control),.(stage,mark=track,role,pairkey=base,n_ctrl=1L,
                  n_mut=1L,offset_log2=log2(autosomal_total/control))]
  rbindlist(list(by_batch,by_pair,pooled,unpaired,extra),use.names=TRUE)
}

# The independent check used exact native BigWig sums. Preserve both the
# full factor and the five-decimal factor used in one downstream check.
native_factors <- function(tracks) {
  groups <- copy(tracks[replicate!="merged"])
  dated <- groups[,total_contrast(.SD),by=.(mark,date)]
  paired <- dated[,.(date="mean_of_date_pairs",n_ctrl=.N,n_mut=.N,
                     offset_log2=mean(offset_log2)),by=mark]
  spread <- groups[,{
    ctrl <- log2(autosomal_total[condition=="ctrl"])
    mut <- log2(autosomal_total[condition=="mut"])
    list(date=c("meanlog_unpaired","within_genotype_sd_log2_total"),n_ctrl=length(ctrl),
         n_mut=length(mut),offset_log2=c(mean(mut)-mean(ctrl),sqrt(mean(c(var(mut),var(ctrl))))))
  },by=mark]
  extra <- tracks[replicate=="merged",total_contrast(.SD),by=.(mark=file.path(dirname(track),mark))]
  extra[,date:="merged_pair"]
  result <- rbindlist(list(dated,paired,spread,extra),use.names=TRUE)
  setnames(result,c("mark","date","offset_log2"),c("set","pair","log2_factor"))
  result
}

