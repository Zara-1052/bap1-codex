# Rscript verification/external/check_55pr0304.R
# Verify every retained site and all assignments independently of
# outcome agreement. The original review required predictions within
# 1e-6 points. Products with a second predictor up to about 100
# allow 2.2e-4. Compare weights at 1e-9 absolute and require exact
# equality of the set of positively weighted sites and every bin.
source("verification/core/compare.R")
source("shared/formats.R")
source("55_pool_review/calibrated_labels.R")
legacy <- "verification/external/iterations/55pr"
results <- list()
for (file in list.files("55_pool_review/calibrated",pattern="[.]rds$",full.names=TRUE)) {
  name <- sub("[.]rds$","",basename(file))
  x <- readRDS(file)
  y <- read_npz(file.path(legacy,paste0(name,".npz")))
  for (field in names(y)) {
    a <- x[[field]]
    b <- y[[field]]
    stopifnot(length(a)==length(b),identical(dim(a),dim(b)),!anyNA(a),!anyNA(b))
    limit <- switch(field,predictions=1e-6,features=2.2e-4,weights=1e-9,0)
    d <- abs(a-b)
    at <- which.max(d)
    if (field=="weights") stopifnot(all((a>0)==(b>0)))
    results[[paste(name,field)]] <- data.frame(name,field,n=length(a),changed=sum(d!=0),
             failed=sum(d>limit),max_abs=max(d),at=at,current=as.numeric(a[at]),
             reference=as.numeric(b[at]),limit)
  }
}
checks <- dplyr::bind_rows(results)
print(aggregate(cbind(n,failed)~field,checks,sum))
print(aggregate(max_abs~field,checks,max))
write_precise(checks,"verification/external/55pr0304.tsv")
stopifnot(nrow(checks)==16*4+64*5,sum(checks$failed)==0)

# At original labels, verify order and predicted columns against
# the independently fitted 55a release for every one of eight screens.
grid <- read_grid()
comparisons <- list()
panels <- read_tsv("55_regulatory/tables/calibration_gain_quadratic.tsv")
for (i in seq_len(nrow(panels))) {
  tag <- panels$name[i]
  screen <- sub("gain_quadratic_([12]{2})_.*","\\1",tag)
  x <- readRDS(file.path("55_pool_review/calibrated",paste0("normal_",screen,"_00.rds")))
  pred <- readRDS(file.path("55_regulatory/tables",paste0(tag,".rds")))
  stopifnot(nrow(pred)==length(x$rows),all(grid$chrom[x$rows]==pred$chrom),all(grid$start[x$rows]==pred$start))
  j <- match(1L+c(panels$calibration_early[i],panels$calibration_adult[i]),x$targets)
  v <- x$predictions[,c(j,j+6L)]
  colnames(v) <- c("pred_p12","pred_adult","pred_p12h","pred_adulth")
  comparisons[[tag]] <- compare_tables(as.data.frame(v),pred[colnames(v)],tag,
                       numeric_fields=colnames(v),atol=1e-6)
}
save_comparison(dplyr::bind_rows(comparisons),"verification/external/55pr03_observed.tsv")
