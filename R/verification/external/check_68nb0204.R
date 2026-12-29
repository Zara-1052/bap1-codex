# Rscript verification/external/check_68nb0204.R
# Check original packed upper triangles and all per-panel metadata.
# Orthogonality is the residual of a numerical solve, independently
# bounded by 1e-6 by both implementations. Gram entries from hundreds
# of thousands of samples allow 1e-7 absolute for cancellation, 1e-11
# relative for large sums. All dimensions and ranks must match exactly.
source("verification/external/nano_products.R")
source("68_response/local_response.R")
data.table::setDTthreads(1L)
checks <- list()
for (tag in c("phenotype","additional","exact_words")) {
  x <- readRDS(file.path(response_tables,paste0(tag,"_moments.rds")))
  y <- read_npz(file.path(nano_reference,paste0(tag,"_moments.npz")))
  test <- paste0(tag,"_index.tsv")
  compare <- if (tag=="exact_words") "orthogonality" else character()
  checks[[tag]] <- compare_tables(file.path(response_tables,test),file.path(nano_reference,test),tag,
          numeric_fields=compare,atol=1e-6)
  fields <- y$fields
  packed <- lapply(x$matrices,function(m) {
    stopifnot(identical(colnames(m),fields),identical(rownames(m),fields),
              max(abs(m-t(m)))==0,all(is.finite(m)))
    t(m)[lower.tri(m,diag=TRUE)]
  })
  checks[[paste0(tag,"_products")]] <- product_comparison(packed,y$values,tag,x$index,1e-7,1e-11)
  if (tag=="phenotype") {
    summary <- read_tsv(file.path(response_tables,"response_eligibility.tsv"))
    for (version in c("primary","strict")) {
      v <- x$index[x$index$version==version,]
      total <- aggregate(dyads~group+split,v,sum)
      j <- match(paste(summary$group,summary$split),paste(total$group,total$split))
      expected <- if (version=="primary") summary$primary else summary$strict_paired
      stopifnot(all(total$dyads[j]==expected))
    }
  }
}
diag <- read_tsv(file.path(response_tables,"fixed_design_check.tsv"))
for (name in c("early","repeated")) {
  file <- if (name=="early") "validate_unreduced.log" else "validate_phenotype.log"
  body <- readLines(file.path("../investigations/nanopore/logs",file))
  lines <- grep("maximum crossproduct gap",body,value=TRUE)
  numbers <- do.call(rbind,lapply(lines,function(line) {
    first <- strsplit(line," ")[[1]]
    c(as.integer(first[1:2]),as.integer(gsub("[^0-9]","",first[c(4,6,8)])))
  }))
  now <- diag[diag$version==name,]
  stopifnot(all(numbers==as.matrix(now[c("dyads","tiles","words","components","df_word")])),
        all(now$error<1e-8),all(now$orthogonality<1e-6))
  print(now)
}
save_comparison(dplyr::bind_rows(checks),"verification/external/68nb0204.tsv")
