# Rscript verification/contacts/check_91j.R
source("verification/contacts/compare.R")
out <- "91_alignment/tables"
audit <- "../reviews/opus_audit/align_filters"
checks <- list()
for (v in c("mecp2_adult","p12ub_250823","ring1b_3rep","adultub_fullpeak","p12ub_250823x2","ring1b_3repx2")) {
    a <- fread(file.path(out,"calls",paste0(v,".tsv")))
    b <- fread(file.path(audit,"results",paste0(sub("x2$","_x2",v),"_calls_by_setting.tsv")))
    for (x in names(b)[vapply(b,is.numeric,TRUE)]) set(a,j=x,value=round(a[[x]]*1e4)/1e4)
    checks[[v]] <- check_columns(a,b,v,keys="setting")
}
# Exact reporting precision of call_diagnostics.log.
a <- fread(file.path(out,"p12_switch_summary.tsv"))
checks$p12 <- check_columns(a[,.(group,sites,up_Q0,block,Ctrl=round(Ctrl_pct/100,3),Mut=round(Mut_pct/100,3))],
           data.table(group=c("gained","lost","prior"),sites=c(278,23,2042),up_Q0=c(277,3,1883),
                     block=c(3,0,10),Ctrl=0,Mut=0),"P12 changes",keys="group")
s <- fread(file.path(out,"s48_calls.tsv"))
s[,`:=`(max_log10_q=signif(max_log10_q,3),fold_r=round(fold_r,4))]
checks$s48 <- check_columns(s,data.table(matched=36804,n=36804,calls=8248,max_log10_q=.0694,fold_r=.9987),
                       "S48 replacement")
m <- fread(file.path(out,"fits/S48_replacement.tsv.gz"))
stopifnot(sum(m$pair_counts!=m$direct)==15903L)
a <- fread(file.path(out,"chr8_calls.tsv"))
b <- data.table(version=rep(c("mecp2_adult","ring1b_3rep","p12ub_250823"),each=4),
                setting=c("Q0","Q15","Q30","Q15D"),sites=rep(c(133,86,186),each=4),
                lab_calls=rep(c(44,6,15),each=4),lab_up=rep(c(43,2,15),each=4),
                calls=c(44,44,43,45,6,6,8,4,13,10,7,9),up=c(43,43,42,44,2,2,2,2,13,10,7,9))
checks$block <- check_columns(a,b,"diagnostic chromosome 8 block",keys=c("version","setting"))
write_comparisons(checks,"91j.tsv")
