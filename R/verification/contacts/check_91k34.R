# Rscript verification/contacts/check_91k34.R
source("verification/contacts/compare.R")
out <- "91_alignment/tables"
folder <- file.path(out,"diffbind")
ref <- "../reviews/opus_audit/align_filters/verify"
summary <- fread(file.path(out,"native_comparisons.tsv"))
checks <- list()
# count reports are decimal exports. Use 1e-10 relative for independent
# local dispersion fits and 1e-13 absolute on ordinary estimates, exact
# identities, NA and signs. Preserve small positive probabilities.
for (id in summary$test) {
    prior <- file.path(ref,"results/harness",paste0(id,"_report.tsv.gz"))
    b <- fread(prior)
    a <- fread(file.path(folder,paste0(id,"_report.tsv.gz")))
    b[,direction:=ifelse(FDR<.05,sign(Fold),0)]
    keys <- c("seqnames","start","end")
    checks[[id]] <- check_columns(a,b,id,keys=keys,fields=setdiff(names(b),c("p.value","FDR")),
                 tolerance=1e-13,relative=1e-10,exact=c("direction","width","strand"))
    checks[[paste0(id,"_p")]] <- check_columns(a,b,paste(id,"probabilities"),keys=keys,
                 fields=c("p.value","FDR"),relative=1e-10)
    norm <- paste0(id,"_normalization.txt")
    old <- paste0(id,"_norm.txt")
    checks[[norm]] <- check_columns(data.table(text=readLines(file.path(folder,norm))),
        data.table(text=readLines(file.path(ref,"results/harness",old))),paste(id,"normalization"))
    log <- readLines(file.path(ref,"logs",paste0("harness_",id,".log")))
    original <- trimws(sub(".*library sizes: ","",grep("library sizes:",log,value=TRUE)))
    parts <- tstrsplit(strsplit(original," +")[[1]],"=",fixed=TRUE)
    checks[[paste0(id,"_depth")]] <- check_columns(fread(file.path(folder,paste0(id,"_sizes.tsv"))),
       data.table(library=parts[[1]],records=as.numeric(parts[[2]])),paste(id,"sizes"),keys="library")
}
# Direct checks of the verifier's independent comparison reports.
lines <- grep("^sum",readLines(file.path(ref,"logs/compare_reports.log")),value=TRUE)
values <- rbindlist(lapply(lines,function(line) {
    label <- sub(":.*","",line)
    v <- sub(".*: rows ","",line)
    num <- as.numeric(regmatches(v,gregexpr("[0-9]+[.]?[0-9]*",v))[[1]])
    data.table(test=paste0(if (num[1]>30000) "p12_" else "ring1b_",label),rows=num[1],
               shared_rows=num[2],calls=num[3],up=num[4],down=num[5],shared_calls=num[6],
               jaccard=num[7],sign_disagreements=num[8],spearman=num[9])
}))
summary[,`:=`(jaccard=round(jaccard,3),spearman=round(spearman,4))]
checks$overlap <- check_columns(summary,values,"native comparisons",keys="test")
x <- fread(file.path(out,"p12_depth_aggregate.tsv"))
checks$loss <- check_columns(x[,.(label,pooled=round(pooled*100,4),mean=round(mean*100,4),shift=round(shift,4))],
    data.table(label=c("ctrl","mut"),pooled=c(6.8399,5.6803),mean=c(6.9205,5.7287),shift=-.0178),
    "P12 depth",keys="label")
x <- fread(file.path(out,"ring_depth_shifts.tsv"))
checks$ring <- check_columns(as.data.table(round(as.matrix(x),3)),data.table(pair=1:3,before=c(.147,-.407,-1.139),
       after=c(-1.203,-.681,.016),shift=c(-1.349,-.274,1.155)),"RING1B shifts",keys="pair")
write_comparisons(checks,"91k34.tsv")
