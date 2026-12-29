# Rscript verification/external/check_78d.R
# Correlation tolerance 2e-12 on centered signals. Recover the
# exact scanner mean bit pattern by reading the decimal back as f32.
# The best match, threshold, genotypes, barcodes and halves are exact.
source("verification/core/compare.R")
source("78_cortical_tet/array_inputs.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/78"
result <- list()
for (version in c("historical","documented")) {
  f <- array_path(version)
  calls <- read_tsv(file.path(f,"array_label_check.tsv.gz"))
  assigned <- read_tsv(file.path(f,"array_correspondence.tsv"))
  ref <- dplyr::bind_rows(lapply(c("BS","bACE"),function(assay) {
    z <- read_parquet(file.path(replay,paste0(version,"_",assay,"_r.parquet")))
    tidyr::pivot_longer(z,cols=-raw,names_to="processed",values_to="centered_r")
  }))
  result[[version]] <- compare_tables(calls,ref,paste(version,"correlations"),c("raw","processed"),"centered_r",2e-12)
  result[[paste(version,"assignment")]] <- compare_tables(assigned,
     read_parquet(file.path(replay,version,"array_correspondence.parquet")),
     paste(version,"retained labels"),"processed","centered_r",2e-12)
  shared <- read_tsv(file.path(f,"first_chip_split.tsv"))
  bridge <- read_parquet(file.path(replay,"bridge.parquet"))
  keys <- c("processed","raw","chip","position","half")
  result[[paste(version,"overlap")]] <- compare_tables(shared[shared$shared_chip,keys],bridge[keys],
                                            paste(version,"initial bridge"),"processed")
  if (version=="historical") {
    design <- read_tsv(file.path(old,"array_design.tsv"))
    design$mean <- float32(design$mean)
    result$design <- compare_tables(file.path(f,"array_design.tsv"),design,"processed means","tag")
    result$old <- compare_tables(calls,file.path(old,"array_label_check.tsv.gz"),
                         "original label check",c("raw","processed"),"centered_r",2e-12)
    result$split <- compare_tables(assigned,file.path(old,"array_correspondence.tsv"),
                           "original correspondence","processed","centered_r",2e-12)
  }
  top <- dplyr::slice_max(dplyr::group_by(ref,processed),centered_r,n=1,with_ties=FALSE)
  selected <- read_tsv(file.path(f,"eligible_samples.tsv"))
  stopifnot(!anyDuplicated(selected$processed))
  j <- match(selected$processed,top$processed)
  stopifnot(all(selected$raw==top$raw[j]),all(selected$corroborated==(top$centered_r[j]>.8)))
}
save_comparison(do.call(rbind,result),"verification/external/78d.tsv")
