# Rscript verification/external/check_68df.R
# Compare every strand in every biological grid, including zeros.
# Count decisions and integer totals must agree exactly. Positive
# control percentages allow 1e-12 tolerance for division only.
source("verification/core/compare.R")
source("68_nanopore/nano_inputs.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
archive <- "../investigations/nanopore/results"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/nanopore")
ev <- arrays <- list()
for (sample in nano_ids) {
  for (type in c("bed","counts","depth")) {
    file <- paste0(sample,"_",type,".tsv")
    x <- read_tsv(file.path(nano_tables,file))
    y <- read_tsv(file.path(archive,file))
    fields <- setdiff(names(y),c("bytes","sha256"))
    ev[[file]] <- compare_tables(x[fields],y[fields],file)
    if (type=="counts") hashes <- y
  }
  for (chr in autosomes) {
    path <- file.path(cache,sample,paste0(chr,".npz"))
    stopifnot(digest::digest(file=path,algo="sha256")==hashes$sha256[match(chr,hashes$chrom)])
    a <- read_nano_count(chr,sample)
    b <- read_npz(path)
    stopifnot(all(b$fields==nano_fields),identical(dim(b$counts),dim(a)),all(b$sample==sample))
    for (j in 1:7) {
      left <- a[, ,j]
      right <- b$counts[, ,j]
      different <- which(left!=right)
      first <- if (length(different)) different[1] else NA_integer_
      arrays[[paste(sample,chr,j)]] <- data.frame(sample,chr,field=nano_fields[j],slots=length(left),
         zeros=sum(!left),changed=length(different),maximum=max(abs(left-right)),at=first,
         actual=left[first],expected=right[first])
    }
    cat(sample,chr,length(a),"count entries\n")
  }
}
tab <- dplyr::bind_rows(arrays)
write_precise(tab,"verification/external/68d_arrays.tsv")
print(aggregate(cbind(slots,changed)~sample,tab,sum))
file <- "public_totals.tsv"
ev$report <- compare_tables(file.path(nano_tables,file),file.path(archive,file),"public",c("sample","minimum"),
                            c("pct_M","pct_H"),1e-12)
save_comparison(do.call(rbind,ev),"verification/external/68df.tsv")
stopifnot(sum(tab$changed)==0)
