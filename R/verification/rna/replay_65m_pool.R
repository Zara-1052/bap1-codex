# From research/R in mariner_env   Rscript verification/rna/replay_65m_pool.R
# Redirect all R writes in memory. Use the historical count handoff
# independently of the regenerated R section. Save the unrounded results.
origin <- "../reviews/opus_audit/meth_result4"
destination <- file.path(Sys.getenv("METH4_REPLAY","verification/rna/iterations/65_context"),"pool")
stopifnot(dir.create(destination,recursive=TRUE,showWarnings=FALSE))
script <- file.path(origin,"code/models.R")
code <- readLines(script)
code[startsWith(code,"here <-")] <- 'here <- origin'
code[startsWith(code,"f <- gzfile(")] <- 'saveRDS(full,file.path(destination,"pool_models.rds"))'
code[startsWith(code,"write.table(cal,")] <- 'saveRDS(cal,file.path(destination,"sex_calibration.rds"))'
stopifnot(!any(grepl("write[.]|gzfile[(]",code)))
cat(script,digest::digest(file=script,algo="sha256"),"\n")
capture <- function(label,objects) {
  path <- file.path(destination,paste(ctx,cls,mk,label,sep="_"))
  saveRDS(objects,paste0(path,".rds"))
}
code <- sub("  test <- glmQLFTest",paste0('  capture("paired",list(design=model,rows=which(keep),',
             'count_digest=digest::digest(k,algo="sha256"),offset=unique(c(fit$offset)),',
             'dispersion=fit$dispersion,df=fit$df.total,prior=fit$df.prior))\n  test <- glmQLFTest'),code,fixed=TRUE)
code <- sub('          q <- p.adjust(r$p, "BH")',
  '          capture(paste("sex",xn,coef,sep="_"),list(design=dd,fit=r))\n          q <- p.adjust(r$p, "BH")',code,fixed=TRUE)
print(grep("capture|saveRDS",code,value=TRUE))
eval(parse(text=code))
cat("Saved raw models from the supplied integer counts in",destination,"\n")
