# Rscript verification/external/check_85c.R
# Exact ordered signatures of all double-precision matrices and
# missingness masks. Check all observed responses at source precision.
source("verification/core/compare.R")
source("85_window_prediction/held_windows.R")
data.table::setDTthreads(1L)
x <- study_inputs()
models <- window_models()
old <- "../investigations/discordance/results"
capture <- "verification/external/iterations/85/review"
sign_raw <- function(bytes) digest::digest(bytes,algo="sha256",serialize=FALSE)
tests <- matrices <- list()
for (fold in 0:1) {
  z <- one_screen(x,fold+1L)
  ref <- read_parquet(file.path(capture,paste0(fold,"_outcomes.parquet")))
  tests[[paste0("pools",fold)]] <- compare_tables(z[names(ref)],ref,paste("pool contrast",fold))
  for (name in names(models)) {
    a <- as.matrix(z[models[[name]]])
    storage.mode(a) <- "double"
    bad <- is.na(a)
    a[bad] <- 0
    hash <- sign_raw(writeBin(as.vector(t(a)),raw(),size=8L,endian="little"))
    mask <- sign_raw(as.raw(t(bad)))
    matrices[[paste(fold,name)]] <- data.frame(fold,model=name,n=nrow(a),p=ncol(a),sha=paste(hash,mask))
  }
}
tests$terms <- compare_tables(file.path(window_tables,"context_terms.tsv"),file.path(old,"context_terms.tsv"),"terms")
hashes <- dplyr::bind_rows(matrices)
write_precise(hashes,"verification/external/85c_matrices.tsv")
tests$matrix <- compare_tables(hashes,file.path(capture,"models.tsv"),"ordered matrices",c("fold","model"))
membership <- read_tsv(file.path(window_tables,"screen_membership.tsv.gz"))
stopifnot(!anyDuplicated(membership[c("screen","site")]),all(membership$x_fold==as.integer(sub("chr","",membership$chrom))%%5))
for (s in 1:2) {
  d <- membership[membership$screen==s, ]
  print(table(d$arm,d$Ub_hi))
}
save_comparison(do.call(rbind,tests),"verification/external/85c.tsv")
