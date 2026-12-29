# Rscript verification/contacts/check_91h2.R
source("verification/contacts/compare.R")
folder <- "91_alignment/tables/summits"
a <- rbindlist(lapply(list.files(folder,"_summary.tsv$",full.names=TRUE),fread))
a[,`:=`(median=round(median,6),constant=round(constant,4),within=round(within,4),correlation=round(correlation,6))]
prior <- data.table(test=rep(c("p12_true","p12_false"),each=2),column=rep(c("ctrl3","mut4"),2),
              matched=39338L,sites=39338L,median=rep(c(1.646012,3.292025),each=2),
              constant=c(1,1,.8293,.8431),within=c(1,1,.8366,.8464),
              correlation=c(1,1,.999941,.99991),sizes=rep(c("17898684/13064488","8949342/6532244"),each=2))
checks <- list(check_columns(a[startsWith(test,"p12")],prior,"P12 both modes",keys=c("test","column")))
folder <- "../reviews/opus_audit/align_filters/verify/logs"
files <- c(ub_261011="probe261011_sumTRUE.log",ub_261012="probe261012_sumTRUE.log",zub_260401="probe260401ub_sumTRUE.log")
for (id in names(files)) {
    lines <- grep("RESULT summits=",readLines(file.path(folder,files[id])),value=TRUE)
    fields <- function(pattern) sub(paste0(".*",pattern,"([^, )]+).*"),"\\1",trimws(lines))
    b <- data.table(column=sub(":$","",fields("summits=TRUE ")),sites=as.integer(fields("sites ")),
              matched=as.integer(fields("matched ")),positive=as.integer(fields("both>0 ")),
              constant=as.numeric(fields("frac ")),within=as.numeric(fields("0.5% ")),
              correlation=as.numeric(fields("cor ")),sizes=fields("libsizes "))
    stopifnot(!anyNA(b))
    checks[[id]] <- check_columns(a[test==id],b,id,keys="column")
}
write_comparisons(checks,"91h2.tsv")
