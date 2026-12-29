# Rscript verification/contacts/check_92h4.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/identity"
old <- "../reviews/opus_audit/provenance/verify"
pairs <- fread(file.path(d,"pairs_1kb.tsv"))
best <- fread(file.path(d,"best_1kb.tsv"))
bins <- fread(file.path(d,"bins_1kb.tsv.gz"))
checks <- list()
for (k in c(me3="H3K27me3",ac="H3K27ac",ub="H2AK119ub")) {
    lab <- switch(k,H3K27me3="me3",H3K27ac="ac",H2AK119ub="ub")
    ref <- fread(file.path(old,"results",paste0("v3_identity_",k,".tsv")))
    # Cumulative value-by-base integration on the original BigWig vs
    # direct sums of 20 exact 50 bp cells. Allow 1e-9 in Pearson r for
    # subtraction of large totals and differences in reduction order.
    checks[[lab]] <- check_columns(pairs[mark==lab],ref,paste(k,"correlations"),keys=c("plotted","public"),
                                  tolerance=1e-9)
    winners <- ref[order(-resid_r),.(public=public[1],second=public[2],
                          runner_up=resid_r[2]),by=plotted]
    checks[[paste0(k,"_best")]] <- check_columns(best[mark==lab],winners,paste(k,"winners"),
                                               keys="plotted",tolerance=1e-9)
    line <- grep("^bins kept",readLines(file.path(old,"logs",paste0("v3_identity_",k,".log"))),value=TRUE)
    n <- as.integer(strsplit(line," ")[[1]][c(3,5)])
    checks[[paste0(k,"_bins")]] <- check_columns(data.table(n=sum(bins[[lab]]),all=nrow(bins)),
                            data.table(n=n[1],all=n[2]),paste(k,"kept windows"))
}
# The earlier raw 50 bp chr19 check from 24a0 used the same source
# archives and observed all library identities in the same direction.
previous <- fread("24_scale/tables/track_identity_chr19.tsv")
checks$prior <- check_columns(best,previous[,.(file=track,library=best_public)],
                              "cross-check against 24a0",keys="file")
write_comparisons(checks,"92h4.tsv")
