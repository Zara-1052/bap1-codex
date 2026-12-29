# Reconstructed cross-products by chromosome, stage and ordered panel.
# Require exact membership counts and order. Retain the support audit's
# matrix tolerance (1e-7 absolute + 1e-9 relative) for different BLAS
# products and reductions of up to a million rows. Report each largest
# difference by source, row and column. No estimate is rounded first.
source("shared/formats.R")
source("verification/core/compare.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
compare_moments <- function(stages,label,root="53_sequence") {
  old <- "../investigations/sequence/results"
  cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence")
  checks <- list()
  arrays <- list()
  for (stage in stages) {
    file <- paste0(stage,"_files.tsv")
    hashes <- read_tsv(file.path(old,file))
    log <- read_tsv(file.path(root,"tables",file))
    checks[[stage]] <- compare_tables(log[1:2],hashes[1:2],stage)
    for (j in seq_len(nrow(hashes))) {
      chr <- hashes$chrom[j]
      path <- file.path(cache,stage,chr)
      npz <- paste0(path,".npz")
      index <- paste0(path,".parquet")
      rds <- file.path(root,stage,paste0(chr,".rds"))
      stopifnot(digest::digest(file=npz,algo="sha256")==hashes$sha256[j],
          digest::digest(file=index,algo="sha256")==hashes$index_sha256[j],
          digest::digest(file=rds,algo="sha256")==log$sha256[j])
      record <- readRDS(rds)
      ref <- read_parquet(index)
      key <- paste(stage,chr)
      checks[[key]] <- compare_tables(record$meta,ref,key)
      original <- read_npz(npz)
      for (source in names(original)) {
        rows <- which(record$meta$source==source)
        a <- record$matrices[rows]
        b <- original[[source]]
        stopifnot(length(a)==dim(b)[1],all(record$meta$index[rows]==seq_along(a)-1L))
        values <- if (length(a)==1L) array(a[[1]],dim=c(1L,dim(a[[1]]))) else
                         aperm(simplify2array(a,higher=TRUE),c(3L,1L,2L))
        stopifnot(identical(dim(values),dim(b)),all(is.finite(values)),all(is.finite(b)))
        error <- abs(values-b)
        fail <- error>1e-7+1e-9*abs(b)
        location <- arrayInd(which.max(error),dim(error))
        at <- location[1]
        cells <- ncol(a[[1]])*nrow(a[[1]])
        summary <- record$meta[rows, ]
        summary$stage <- stage
        summary$entries <- cells
        summary$changed <- rowSums(error!=0)
        summary$failed <- rowSums(fail)
        summary$max_error <- apply(error,1,max)
        summary$matrix_row <- NA_integer_
        summary$matrix_column <- NA_integer_
        summary$matrix_row[at] <- location[2]
        summary$matrix_column[at] <- location[3]
        arrays[[paste(key,source)]] <- summary
      }
      cat(stage,chr,nrow(ref),"matrices\n")
    }
  }
  output <- file.path("verification/external",label)
  rows <- dplyr::bind_rows(arrays)
  write_precise(rows,paste0(output,"_matrices.tsv.gz"))
  print(aggregate(cbind(entries,changed,failed)~stage,rows,sum))
  print(head(rows[order(-rows$max_error), ]))
  save_comparison(do.call(rbind,checks),paste0(output,".tsv"))
  stopifnot(sum(rows$failed)==0)
}
