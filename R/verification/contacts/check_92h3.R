# Rscript verification/contacts/check_92h3.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/identity"
root <- "../reviews/opus_audit"
old <- file.path(root,"code_main/verify")
# One native BigWig summary query per track, alternative exact span
# integrals. Allow 1e-11 for Pearson sums over as many as 275,000 bins.
checks <- list()
for (id in c("best","pairs")) {
    a <- fread(file.path(d,paste0("chr18_",id,".tsv")))
    b <- fread(file.path(old,"results",paste0("me3_track_identity_chr18_",id,".tsv")))
    checks[[id]] <- check_columns(a,b,paste("chr18",id),
          keys=c("track",if(id=="pairs") "library" else "metric"),tolerance=1e-11)
}
logs <- readLines(file.path(old,"logs/me3_track_identity_chr18.log"))
info <- strsplit(grep("^[0-9:]+ H3K27me3Late",logs,value=TRUE)," ")
counts <- rbindlist(lapply(info,function(x) data.table(library=x[2],run=x[3],
                                     date=x[5],fragments=as.numeric(x[4]))))
checks$counts <- check_columns(fread(file.path(d,"chr18_counts.tsv"),colClasses=list(character="date")),
            counts,"chr18 fragment totals",keys="run")
checks$bins <- check_columns(fread(file.path(d,"chr18_bins.tsv.gz"))[,.(kept=sum(keep))],
            data.table(kept=274312L),"chr18 eligible bins")
a <- fread(file.path(d,"chr19_pairs.tsv"))
b <- fread(file.path(root,"provenance/results/me3_track_identity.tsv"))
checks$coarse <- check_columns(a,b,"chr19 public pairs",keys=c("plotted","public"),tolerance=1e-11)
checks$winners <- check_columns(fread(file.path(d,"chr19_best.tsv")),
       b[order(-r),.(best=public[1],second=public[2]),by=plotted],"chr19 top matches",keys="plotted")
write_comparisons(checks,"92h3.tsv")
