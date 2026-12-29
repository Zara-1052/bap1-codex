# From research/R    Rscript verification/rna/check_65gb04.R
source("verification/rna/gst_checks.R")
checks <- list()
checks$primary <- check_gst(old_runs,"aug_s48_sensitivity.tsv",read_gst("aug_s48_sensitivity.tsv"),"model")
checks$verify <- check_gst(old_runs,"v_aug_drop_one.tsv",read_gst("aug_drop_one.tsv"),"dropped",TRUE)
diagnostics <- read_gst("aug_models.tsv")
expect <- data.frame(calls=c(8248,8248,10177),up=c(6483,6483,7748),down=c(1765,1765,2429),
                     mismatches=c(0,0,1941))
checks$design <- compare_sheet(diagnostics[names(expect)],expect,"v_aug_refit.log designs")
keys <- read_gst("raw_aug.rds")$interval
lab <- read_results("aug")
j <- match(peak_key(keys),peak_key(lab))
stopifnot(!anyNA(j),!anyDuplicated(j),nrow(keys)==nrow(lab))
lab <- lab[j,]
released <- ifelse(lab$FDR<.05,sign(lab$Fold),0L)
fit <- function(name) read_gst(file.path("aug_fits",paste0(name,".rds")))$counts
arrays <- list()
for (name in c("primary","plain","no_filter")) {
  arrays[[name]] <- part4(name,fit(name)$call,released)
}
for (name in c("log2FoldChange","pvalue","padj","call")) {
  arrays[[paste("uncentered",name)]] <- part4(paste("uncentered",name),
        fit("uncentered")[[name]],fit("drop_S48mut1")[[name]])
}
spaced <- fit("without")
alternative <- fit("integer_step")
verifier <- fit("drop_S48mut1")
arrays$integral <- part4("changed step before centering",spaced$call,alternative$call)
idx <- which(spaced$call!=verifier$call)
observed <- read_gst("s48_normalization.tsv")
arrays$different <- part4("S48 centering rows",peak_key(observed),peak_key(keys[idx,]))
stopifnot(length(idx)==17L)
# The original analysis tested signed labels. Full laboratory p and q
# are also present. Record where that stronger test is unsupported.
probability <- function(x,y,label) {
  i <- !is.na(x) & !is.na(y)
  a <- abs(x[i]-y[i])
  bad <- which(i)[a>1e-8*abs(y[i])]
  data.frame(model=label,n=length(x),max_abs=max(a),
             above_tolerance=length(bad),missing=sum(is.na(x)!=is.na(y)),
             max_relative=max(a[y[i]!=0]/abs(y[i][y[i]!=0])),
             decision=sum((!is.na(x) & x<.05)!=(!is.na(y) & y<.05)),first=bad[1])
}
diagnosis <- do.call(rbind,lapply(c("primary","plain","no_filter"),function(name) {
  d <- fit(name)
  rbind(probability(d$pvalue,lab$p.value,paste(name,"p")),
        probability(d$padj,lab$FDR,paste(name,"q")))
}))
print(diagnosis)
write_precise(diagnosis,file.path(gst_checks,"65gb04_release.tsv"))
finish_gst(checks,"b04")
finish_arrays(arrays,"b04_calls")
