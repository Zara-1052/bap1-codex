# Rscript verification/external/check_88m1013.R
source("verification/external/mature_compare.R")
checks <- list()
key <- c("bands","threshold","selection","arm")
checks$conditional <- measure_test("conditional",c(key,"column"))
checks$assignments <- measure_test("conditional_assignments",c(key,"assignment"))
reference <- read_parquet(file.path(prior,"conditional_windows.parquet"))
x <- load_mature("conditional_windows")
checks$windows <- compare_tables(x,reference,"conditional windows",c("row","assignment"),
                                numeric_fields="w",atol=1e-14)
masks <- load_mature("conditional_masks")
for (tag in names(masks)) {
  meta <- strsplit(tag," ",fixed=TRUE)[[1]]
  bands <- strsplit(meta[1],"+",fixed=TRUE)[[1]]
  measures <- switch(meta[3],none=character(),both=c("ref_P7","ref_P21","screen"),
                     lab="screen",public=c("ref_P7","ref_P21"))
  test <- rep(TRUE,nrow(reference))
  for (a in bands) for (b in measures) test <- test & reference[[paste0(a,"_",b)]]>as.integer(meta[2])
  j <- match(paste(x$row,x$assignment),paste(reference$row,reference$assignment))
  checks[[tag]] <- compare_tables(data.frame(selected=masks[[tag]]),data.frame(selected=test[j]),tag)
}
checks$two <- measure_test("two_band_levels",c("panel","assignment","arm"))
checks$bounds <- measure_test("two_band_bounds",c("panel","mature","metric"))
for (code in c("cg","cac")) {
  key <- c("code","source","assignment","arm")
  name <- paste0(code,"_paired_sites")
  checks[[name]] <- compare_tables(load_mature(name),read_parquet(file.path(paired,"raw",paste0(name,".parquet"))),
                                   name,c("row","coverage"))
  checks[[paste0(code,"support")]] <- measure_test(paste0(code,"_pairs_support"),key,folder=paired)
  checks[[paste0(code,"sums")]] <- measure_test(paste0(code,"_pairs_sums"),c(key,"chrom"),folder=paired)
  checks[[paste0(code,"summary")]] <- measure_test(paste0(code,"_pairs"),
                                            c("code","source","metric","contrast"),folder=paired)
}
cat("Compared",nrow(reference),"window assignments in",length(masks),"restrictions\n")
save_comparison(do.call(rbind,checks),"verification/external/88m1013.tsv")
