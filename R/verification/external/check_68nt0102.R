# Rscript verification/external/check_68nt0102.R
# The count numerator and both strand assignments must be exact,
# even for absent or inverted sites. Decimal parser variation can
# affect the diagnostic maximum rounding residual by up to 1e-11 calls.
source("verification/external/nano_compare.R")
source("68_tissues/ace_inputs.R")
retain <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/nanopore/ace")
evidence <- counts <- list()
for (name in c("ace_sources.tsv","ace_samples.tsv")) {
  evidence[[name]] <- compare_tables(file.path(tissue_tables,name),file.path(nano_reference,name),name)
}
for (id in ace_names) {
  file <- paste0("ace_",id,".tsv")
  a <- read_tsv(file.path(tissue_tables,file))
  b <- read_tsv(file.path(nano_reference,file))
  fields <- setdiff(names(b),c("bytes","sha256"))
  evidence[[id]] <- compare_tables(a[fields],b[fields],id,"chrom","rounding_error",1e-11)
  for (chr in autosomes) {
    x <- ace_counts(chr,id)
    path <- file.path(retain,id,paste0(chr,".npz"))
    stopifnot(digest::digest(file=path,algo="sha256")==b$sha256[b$chrom==chr])
    y <- read_npz(path)
    stopifnot(identical(y$fields,ace_fields),all(y$source==id),identical(dim(x),dim(y$counts)))
    for (k in 1:2) {
      i <- which(x[,,k]!=y$counts[,,k])
      counts[[paste(id,chr,k)]] <- data.frame(id,chr,field=ace_fields[k],
             n=length(x[,,k]),zeros=sum(x[,,k]==0),failed=length(i),at=i[1],
             current=x[,,k][i[1]],reference=y$counts[,,k][i[1]])
    }
    cat(id,chr,length(x),"count entries\n")
  }
}
records <- dplyr::bind_rows(counts)
print(aggregate(cbind(n,zeros,failed)~id,records,sum))
write_precise(records,"verification/external/68nt02_arrays.tsv")
save_comparison(dplyr::bind_rows(evidence),"verification/external/68nt0102.tsv")
stopifnot(sum(records$failed)==0L)
