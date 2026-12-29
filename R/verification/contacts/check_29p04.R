# Check all numerical fields using recorded float32 representation
# for the printed mark medians. The other margins permit only final
# double arithmetic and text rounding, never a changed count or limit.
source("verification/contacts/compare.R")
source("shared/measurements.R")
out <- "29_contacts/tables"
name <- "events_annotations_summary.tsv"
a <- fread(file.path(out,name),na.strings="NA")
b <- fread(file.path("../investigations/polycomb/results",name),na.strings="NA")
stopifnot(identical(names(a),names(b)),identical(a$endpoint,b$endpoint),identical(a$subset,b$subset))
median_fields <- grep("_d_(present|absent)$",names(b),value=TRUE)
for (f in median_fields) b[[f]] <- float32(b[[f]])
exact <- setdiff(names(a),c("case_rate","other_rate","diff","diff_lo","diff_hi",
                            "rr","rr_lo","rr_hi","fraction_events_captured"))
keys <- c("subset","endpoint")
test <- check_columns(a,b,"acquisition rates",keys,tolerance=1e-14,relative=1e-15,exact=exact)
stopifnot(identical(a$rr_hi<1,b$rr_hi<1),identical(a$rr_lo>1,b$rr_lo>1))
# NumPy generated the original sequence. Recreate the original full
# chromosome order independently and compare every resampling count.
draws <- readRDS(file.path(out,"annotation_draws.rds"))
cells <- fread(file.path(out,"annotation_by_chromosome.tsv"))
draw_check <- lapply(names(draws),function(scope) {
  names_chr <- sort(unique(cells[subset==scope,chrom]),method="radix")
  n <- length(names_chr)
  np <- reticulate::import("numpy",convert=FALSE)
  generated <- np$random$default_rng(551944L)$multinomial(n,np$divide(np$ones(n),as.numeric(n)),size=10000L)
  wanted <- reticulate::py_to_r(generated)
  colnames(wanted) <- names_chr
  stopifnot(identical(colnames(draws[[scope]]),names_chr))
  check_columns(draws[[scope]],wanted,paste("PCG64",scope))
})
write_comparisons(c(list(test),draw_check),"29p04.tsv")
