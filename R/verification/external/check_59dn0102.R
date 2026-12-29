# Rscript verification/external/check_59dn0102.R
source("59_cerebellar_dnmt/chromosome_totals.R")
source("verification/external/cerebellar_checks.R")
checks <- list()
checks$eligible <- dnmt_file("eligible","extract",c("group","screen"),character())
checks$words <- dnmt_file("scores","extract","code",c("A","B","TM","D1"),1e-12)
manifest <- recovered_table("extract","derived")
supplied <- read_tsv(file.path(cerebellar_reference,"derived.tsv"))
checks$archive <- compare_tables(manifest,supplied,"reconstructed NPZ identities","chrom")
new <- read_tsv(file.path(dnmt_tables,"derived.tsv"))
# For each omitted raw array, the independent source recovered the
# exact checksum from its receipt. Compare contents, not archive bytes
# across file formats. Keep columns, dyad order, counts and masks exact.
grid <- inputs <- list()
directory <- file.path(recovery,"measure")
expected <- read_npz(file.path(directory,"measurements.npz"))$values
sequence_key <- read_tsv(file.path(directory,"order.tsv"))
n_signed <- length(oriented_fields)
fields <- c(dnmt_count_fields,dnmt_responses,
    as.vector(outer(c(dnmt_terms,dnmt_responses),dnmt_terms,function(k,j) paste0("X",j,"_",k))),
    paste0("aligned_",oriented_fields),paste0("opposed_",oriented_fields))
numeric_terms <- c(dnmt_responses,grep("^X|_sum$",fields,value=TRUE))
per_chromosome <- list()
for (k in seq_along(autosomes)) {
  chr <- autosomes[k]
  previous <- file.path(recovery,"chromosomes",paste0(chr,".npz"))
  path <- file.path(dnmt_chromosomes,paste0(chr,".rds"))
  stopifnot(file_sha(previous)==manifest$sha256[k],file_sha(path)==new$sha256[k])
  original <- read_npz(previous)
  d <- dnmt_panel(chr)
  stopifnot(setequal(names(original),names(d)),length(d$pos)==manifest$rows[k])
  for (field in names(original)) {
    a <- d[[field]]
    b <- original[[field]]
    stopifnot(identical(dim(a),dim(b)),length(a)==length(b))
    bad <- sum(a!=b)
    grid[[paste(chr,field)]] <- data.frame(chrom=chr,field,entries=length(a),bad)
    if (bad) stop(chr," ",field," first difference ",which(a!=b)[1])
  }
  series <- read_products_dnmt(chr)
  for (q in series) {
    id <- q$labels[1,c("mode","sample")]
    i <- q$site
    z <- if (is.null(q$observed)) integer(length(i)) else q$observed
    inputs[[length(inputs)+1L]] <- data.frame(chrom=chr,id,n=length(i),sha=direction_hash(d$pos[i],d$tags[i,],z))
  }
  labels <- dplyr::bind_rows(lapply(series,"[[","labels"))
  entries <- do.call(c,lapply(series,"[[","estimates"))
  values <- t(vapply(entries,function(z) c(z$counts,z$sums,as.numeric(t(z$gram)),as.numeric(t(z$signed))),
                   numeric(length(fields))))
  labels$screen <- as.integer(labels$screen)
  keys <- names(sequence_key)
  tag <- function(a) do.call(paste,a[keys])
  j <- match(tag(sequence_key),tag(labels))
  stopifnot(!anyNA(j),!anyDuplicated(j),nrow(labels)==length(j))
  reference <- expected[,k,]
  colnames(values) <- colnames(reference) <- fields
  # Weighted totals can involve >100000 summands. Keep all counts
  # exact and allow 1e-7 plus 1e-12 relative on sums and products.
  per_chromosome[[chr]] <- compare_tables(data.frame(sequence_key,values[j,],check.names=FALSE),
                   data.frame(sequence_key,reference,check.names=FALSE),paste("products",chr),keys,numeric_terms,1e-7,1e-12)
  cat(chr,length(entries),"sums and matrix packets compared\n")
}
checks$observations <- compare_tables(do.call(rbind,inputs),read_tsv(file.path(directory,"sites.tsv")),
                       "sparse strand selections",c("chrom","mode","sample"))
write_precise(dplyr::bind_rows(grid),"verification/external/59dn_arrays.tsv")
save_comparison(dplyr::bind_rows(c(checks,per_chromosome)),"verification/external/59dn0102.tsv")
