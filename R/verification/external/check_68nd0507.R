# Rscript verification/external/check_68nd0507.R
# Require exact counts at every word, H class, T band and chromosome.
# Sums over large groups allow 1e-9 absolute and 1e-12 relative for
# summation order. Omission tables used 12 digits, reports 10. Allow
# additionally 1e-9 for subtracting two means and jackknife precision.
source("verification/external/nano_compare.R")
source("68_pairs/balanced_backgrounds.R")
a <- readRDS(file.path(pair_tables,"quality_cells.rds"))
b <- read_npz(file.path(nano_reference,"quality_cells.npz"))
stopifnot(identical(a$words,b$words),identical(colnames(a$all_sites),b$columns),
          all(as.numeric(dimnames(a$cells)[[2]])==b$T_low),identical(dimnames(a$cells)[[3]],b$classes))
rows <- list()
for (field in c("cells","lowT","all_sites")) {
  stopifnot(identical(dim(a[[field]]),dim(b[[field]])))
  x <- matrix(a[[field]],ncol=length(b$columns))
  y <- matrix(b[[field]],ncol=length(b$columns))
  colnames(x) <- colnames(y) <- b$columns
  rows[[field]] <- compare_tables(as.data.frame(x),as.data.frame(y),field,
               numeric_fields=setdiff(b$columns,"n"),atol=1e-9,rtol=1e-12)
}
rows$support <- compare_nano(pair_tables,"quality_support.tsv","chrom")
fields <- names(read_tsv(file.path(pair_tables,"quality_omissions.tsv.gz")))
sums <- grep("(^n$|_n$|motifs$)",fields,value=TRUE)
omission_keys <- c("omit","background","sample")
rows$omissions <- compare_nano(pair_tables,"quality_omissions.tsv.gz",omission_keys,
          setdiff(fields,c(omission_keys,sums)),1e-9,5.1e-12)
current <- read_tsv(file.path(pair_tables,"quality.tsv"))
keys <- c("sample","background","metric")
support <- grepl("^n$|_n$|motifs$",current$metric)
for (early in c(FALSE,TRUE)) {
  x <- if (early) read_tsv("68_pairs/historical/quality_first_report.tsv") else current
  y <- if (early) read_tsv("verification/external/iterations/68/quality/quality_first_report.tsv") else
                 read_tsv(file.path(nano_reference,"quality.tsv"))
  name <- if (early) "earlier" else "corrected"
  stopifnot(all(is.na(x$lo)==(support & !early)),all(is.na(x$hi)==(support & !early)))
  tab <- y[grepl("^n$|_n$|motifs$",y$metric),]
  rows[[paste0(name,"_sizes")]] <- compare_tables(x[support,c(keys,"value")],tab[c(keys,"value")],
                   paste0(name,"_sizes"),keys)
  rows[[name]] <- compare_tables(x,y,name,keys,c("value","lo","hi"),1e-9,5.1e-10)
}
save_comparison(dplyr::bind_rows(rows),"verification/external/68nd0507.tsv")
