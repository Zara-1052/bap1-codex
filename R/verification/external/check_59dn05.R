# Rscript verification/external/check_59dn05.R
source("59_cerebellar_dnmt/balanced_coverage.R")
source("verification/external/cerebellar_checks.R")
directory <- file.path(recovery,"balance")
parts <- lapply(autosomes,read_strata)
records <- list()
for (k in 1:19) {
  sets <- parts[[k]]$sites
  for (label in names(sets)) {
    z <- sets[[label]]
    tag <- strsplit(label," ",fixed=TRUE)[[1]]
    sha <- if (tag[2]=="level") direction_hash(z$site-1L,z$key) else direction_hash(z$site-1L,z$side,z$key)
    records[[length(records)+1L]] <- data.frame(chrom=autosomes[k],sample=tag[1],kind=tag[2],
                                      n=length(z$site),sha)
  }
}
checks <- list()
checks$rows <- compare_tables(do.call(rbind,records),read_tsv(file.path(directory,"sites.tsv")),
                               "balancing measurements",c("chrom","sample","kind"))
# Counts are integer. For response and normal level sums over the
# ordered measurements allow 1e-8 points absolute plus 1e-12 relative.
for (kind in c("level","motif")) {
  map <- read_tsv(file.path(directory,paste0(kind,".tsv")))
  ref <- read_npz(file.path(directory,paste0(kind,".npz")))$values
  fields <- c("n",matching_terms,if (kind=="motif") "centered")
  key <- with(map,paste(kind,group,screen,j+1L))
  for (k in 1:19) {
    data <- parts[[k]]$summaries
    own <- do.call(rbind,unname(data[key]))
    previous <- matrix(aperm(ref[,k,,],c(2,1,3)),ncol=length(fields))
    colnames(previous) <- fields
    stopifnot(identical(dim(own),dim(previous)),identical(colnames(own),fields))
    checks[[paste(kind,k)]] <- compare_tables(as.data.frame(own),as.data.frame(previous),
        paste(kind,autosomes[k]),numeric_fields=fields[-1],atol=1e-8,rtol=1e-12)
  }
}
save_comparison(do.call(rbind,checks),"verification/external/59dn05.tsv")
