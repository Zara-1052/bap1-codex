# Rscript verification/rna/check_29t12_t14a.R
source("verification/rna/takei_checks.R")
source("29_takei/site_profiles.R")
checks <- list()
for (label in c("associations.tsv.gz","covariance.tsv","zhao_sources.tsv","reference_input.tsv",
                "reference_values.tsv.gz","reference_agreement.tsv"))
  checks[[label]] <- takei_table(label,atol=1e-12,rtol=1e-11)
# Verify ties before and after preserving the original conversion
# and partition reduction. Keep the differences to the first R run.
exact_text <- function(path) {
  py <- reticulate::import("pandas",convert=FALSE)
  reticulate::py_to_r(py$read_csv(path,sep="\t",float_precision="round_trip"))
}
name <- "takei_reference_values.tsv.gz"
a <- exact_text(file.path(takei_replay,"precision",name))
b <- exact_text(file.path(transfer,name))
prior <- exact_text(file.path(panel_source,name))
stopifnot(identical(a$bin_id,b$bin_id),identical(b$bin_id,prior$bin_id))
ranks <- function(field,first,final,original) {
  data.table(field=field,n=length(first),maximum_initial=max(abs(first-original)),
     maximum_final=max(abs(final-original)),initial=sum(rank(first)!=rank(original)),
     final=sum(rank(final)!=rank(original)))
}
differences <- lapply(names(b)[-1L],function(k) ranks(k,a[[k]],b[[k]],prior[[k]]))
previous <- readRDS(file.path(takei_replay,"precision/laboratory.rds"))
latest <- readRDS(file.path(transfer,"laboratory.rds"))
archived <- read_parquet(file.path(image_archive,"laboratory.parquet"))
index <- match(b$bin_id,latest$bin_id)
stopifnot(identical(latest$bin_id,archived$bin_id))
for (k in c("pc_c","rna_c","hidden","gc","ac_c","me3_c","k36me2_c","k36me3_c"))
  differences[[k]] <- ranks(k,previous[[k]][index],latest[[k]][index],archived[[k]][index])
ranking <- rbindlist(differences)
print(ranking[initial>0 | final>0])
write_precise(ranking,"verification/rna/29t13_ranks.tsv")
stopifnot(all(ranking$final==0L))
for (mode in c("median","fraction")) {
  branch <- file.path(takei_replay,paste0("sites_",mode))
  original <- read_parquet(file.path(branch,"all_sites.parquet"))
  selected <- fread(file.path(branch,"selected.tsv"))
  x <- image_sites(mode,"all")
  top <- image_sites(mode,"single")
  stopifnot(identical(top$landmark,selected$landmark),identical(top$bin_id,selected$bin_id),
            identical(original$landmark,x$landmark))
  checks[[mode]] <- compare_sheet(as.data.frame(x[,names(original),with=FALSE]),original,
                                 mode,atol=1e-10,rtol=1e-11)
  for (method in c("map30","unique")) {
    observed <- site_counts(x,method)
    y <- read_npz(file.path(branch,paste0("counts_",method,".npz")))
    stopifnot(identical(colnames(observed),as.character(y$labels)))
    colnames(y$values) <- colnames(observed)
    label <- paste(mode,method)
    checks[[label]] <- compare_sheet(as.data.frame(observed),as.data.frame(y$values),
      label,atol=0,rtol=0)
  }
}
write_checks(do.call(rbind,unname(checks)),"verification/rna/29t12_t14a.tsv")
