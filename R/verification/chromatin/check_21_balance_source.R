# Rscript verification/chromatin/check_21_balance_source.R
# Regenerate the source-side weights after every 21b chromosome
# passes the original byte receipt. The R weights remain independent.
source("verification/chromatin/compare_tables.R")
source("verification/chromatin/arm_reference.R")
source("shared/precision.R")
chromosomes <- paste0("chr",1:19)
receipts <- rbindlist(lapply(chromosomes,function(chr)
  fread(file.path(arm_proof,paste0("receipt_arms_",chr,".tsv")))))
x <- receipts[stage=="effects"]
stopifnot(all(x$exact),nrow(x)==19L,setequal(x$chrom,chromosomes))
for (i in seq_len(nrow(x))) {
  file <- file.path(replayed,paste0(x$chrom[i],".parquet"))
  stopifnot(digest::digest(file=file,algo="sha256")==x$expected_sha256[i])
}
comparator <- reference_source()
tables <- reticulate::py_to_r(comparator$balance_replay())
reference <- "../investigations/asymmetry/results"
# Use the same effective-size and imbalance thresholds as the R check.
keys <- c("reference","band","selector","chip_split","model","dna_test")
for (name in c("balanced.tsv","balance_checks.tsv.gz")) {
  measured <- fread(file.path(tables,name))
  original <- fread(file.path(reference,name))
  id <- if (startsWith(name,"balanced")) "outcome" else "feature"
  numeric <- setdiff(names(measured)[vapply(measured,is.numeric,TRUE)],c(keys,"N"))
  tol <- if (id=="outcome") 5e-7 else 2e-8
  limits <- list(imbalance=.005,intercept=.0001,ess_ratio=.02,effect=0,chr025=0,chr975=0,ESS=500)
  compare_arms(paste0("source_",id),measured,original,c(keys,id),numeric,
      atol=tol,rtol=if (id=="outcome") 1e-8 else 0,thresholds=limits)
  write_precise(measured,file.path(arm_proof,paste0("source_",name)))
}
cat("Source weights regenerated for",length(list.files(file.path(replayed,"weights"))),"panels\n")

