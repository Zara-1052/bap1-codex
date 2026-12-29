# Rscript verification/external/check_56cx0102.R
source("56_cortex/cortical_sums.R")
source("verification/external/direction_checks.R")
checks <- list()
keys <- c("chrom",cortical_key)
observed <- list()
for (chr in autosomes) {
  x <- cortical_calls(chr)
  a <- read_cortex_sums(chr)
  memberships <- vector("list",nrow(a$design))
  for (j in seq_len(nrow(a$design))) {
    record <- a$design[j,]
    i <- a$indices[[j]]
    sites <- x$sites[i,]
    hashes <- direction_hash(i-1L,sites$grid-1L,sites$region-1L)
    sizes <- length(i)
    for (mode in oriented_classes) {
      orientation <- a$direction[i,mode]
      use <- which(orientation!=0L)
      hashes <- c(hashes,direction_hash(i[use]-1L,orientation[use]))
      sizes <- c(sizes,length(use))
    }
    data <- record[rep(1,5),]
    data$mode <- c("fit",oriented_classes)
    data$split <- as.integer(data$split)
    memberships[[j]] <- data.frame(data,size=sizes,sha=hashes,row.names=NULL)
  }
  observed[[chr]] <- do.call(rbind,memberships)
  cat(chr,nrow(observed[[chr]]),"ordered site and orientation tests\n")
}
ref <- read_tsv(file.path(direction_checks,"cortical/sites.tsv"))
checks$sets <- compare_tables(do.call(rbind,observed),ref,"cortical site memberships",keys)
checks$counts <- direction_file("cortical_design",NULL,keys,folder=cortex_tables)
# Large position sums and Grams can approach 1e9. Allow 1e-7
# absolute plus 1e-12 relative for accumulated products. Integer
# reference indices, counts, signs, and omitted columns remain exact.
checks$levels <- direction_file("cortical_numerators",NULL,keys,1e-7,1e-12,
                exact=c("windows","covered_windows","sites","n"),folder=cortex_tables)
x <- readRDS(file.path(cortex_tables,"cortical_gram.rds"))
y <- aperm(read_npz(file.path(original_direction,"cortical_gram.npz"))$gram,c(2,3,1))
stopifnot(identical(dim(x),dim(y)),all(x[1,1,]==y[1,1,]))
key <- arrayInd(seq_along(x),dim(x))
entries <- data.frame(index=key[,3]-1L,row=key[,1],column=key[,2])
checks$products <- compare_tables(data.frame(entries,value=as.numeric(x)),
       data.frame(entries,value=as.numeric(y)),"cortical cross-products",names(entries),"value",1e-7,1e-12)
save_comparison(do.call(rbind,checks),"verification/external/56cx0102.tsv")
