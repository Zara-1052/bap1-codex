# Rscript verification/external/check_51ab.R
# Exact memberships, signs, source order, denominators, pilot and
# full index offsets. Real-valued matrices sum up to 1.5 million
# terms. Allow 2e-11 relative (different BLAS and reduction order)
# and the source's 1e-6 absolute bound when subtracting large terms.
source("shared/formats.R")
source("shared/precision.R")
source("verification/core/compare.R")
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
data.table::setDTthreads(2L)
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
src <- reticulate::import_from_path("moments",path=normalizePath("../investigations/dyads"),convert=FALSE)
target <- "../investigations/dyads/results"
new <- "51_dyads/tables"
ref <- file.path(Sys.getenv("WORK"),"retained/dyads/fractions")
panels <- readRDS(file.path(new,"panels.rds"))
checks <- list()
compare_panel <- function(record) {
  name <- reticulate::py_to_r(record[[0L]])
  x <- panels[[name]]
  original <- record[[1L]]
  columns <- unlist(reticulate::py_to_r(original$columns$tolist()))
  common <- intersect(c("chrom","start","end","center","ncg","clean","overlapping_gene","row","direction",
      "selected","isolated","tss_dist","cgi","n_core","n_flank","distal","ac_class","d14"),columns)
  if ("gene_id" %in% columns) {
    x$gene_id <- x$id
    common <- c(common,"gene_id")
  }
  y <- reticulate::py_to_r(original[as.list(common)])
  compare_tables(x[common],y,name)
}
items <- reticulate::iterate(src$panels(),compare_panel,simplify=FALSE)
stopifnot(identical(names(panels),vapply(items,function(d) d$table[1],"")))
checks$panels <- do.call(rbind,items)
manifest <- list()
for (mode in c("pilot","full")) {
  path <- if (mode=="pilot") "51_dyads/moments/pilot" else "51_dyads/moments"
  name <- if (mode=="pilot") "fractions_test_matrix.tsv.gz" else "fractions_matrix.tsv.gz"
  x <- read_tsv(file.path(new,name))
  y <- read_tsv(file.path(target,name))
  fields <- setdiff(names(x),"digest")
  checks[[mode]] <- compare_tables(x[fields],y[fields],mode)
  for (chr in unique(y$chrom)) {
    metadata <- y[y$chrom==chr,]
    original <- file.path(ref,paste0(chr,".npz"))
    file <- file.path(path,paste0(chr,".rds"))
    stopifnot(all(metadata$digest==digest::digest(file=original,algo="sha256")),
              all(x$digest[x$chrom==chr]==digest::digest(file=file,algo="sha256")))
    z <- read_npz(original)
    candidate <- readRDS(file)
    for (kind in c("gram","mean")) {
      actual <- do.call(rbind,lapply(candidate[[kind]],as.vector))
      prior <- matrix(z[[kind]],nrow=nrow(actual))
      stopifnot(identical(dim(actual),dim(prior)),all(is.finite(actual)),all(is.finite(prior)))
      error <- abs(actual-prior)
      fail <- error>1e-6+2e-11*abs(prior)
      fields <- metadata[metadata$kind==kind,]
      stopifnot(identical(fields$offset+1L,seq_len(nrow(actual))))
      index <- cbind(seq_len(nrow(actual)),max.col(error,ties.method="first"))
      manifest[[paste(mode,chr,kind)]] <- data.frame(mode,fields[1:11],values=ncol(actual),
              changed=rowSums(error>0),failed=rowSums(fail),max_abs=error[index],
              term=index[,2],actual=actual[index],prior=prior[index])
    }
  }
}
records <- do.call(rbind,manifest)
print(aggregate(cbind(values,changed,failed)~mode+kind,records,sum))
print(records[which.max(records$max_abs),])
write_precise(records,"verification/external/51b_matrices.tsv.gz")
save_comparison(do.call(rbind,checks),"verification/external/51ab.tsv")
stopifnot(sum(records$failed)==0)
