# From research/R in mariner_env run   Rscript verification/rna/check_fragment_inputs.R
# Reconcile raw counts in all six intronic categories and all 36 entries of
# each local tile. Set RNA_FRAGMENT_SAMPLE to isolate a single completed BAM.
source("verification/rna/check_table.R")
source("shared/formats.R")
reference_root <- "/data2/codex/work/retained"
long <- file.path(reference_root,"long_genes")
local <- file.path(reference_root,"local_rna/tiles")
saf <- "17_introns/tables/intron.saf"
tile <- "18_local_rna/tables/tile_sites.tsv"
hash <- function(file) strsplit(system2("sha256sum",shQuote(file),stdout = TRUE)," +")[[1]][1]
stopifnot(hash(saf) == hash(file.path(long,"intron.saf")),
          hash(tile) == hash(file.path(local,"tile_sites.tsv")))
print(c(saf = hash(saf),tiles = hash(tile)))
qc <- read.delim("../investigations/local_rna/results/tile_bam_qc.tsv")
one <- Sys.getenv("RNA_FRAGMENT_SAMPLE")
samples <- if (nzchar(one)) one else qc$sample
stopifnot(all(samples %in% qc$sample))
rows <- list()
for (sample in samples) {
  cat("Checking",sample,"\n")
  x <- read.delim(file.path("17_introns/pairs",paste0(sample,".tsv.gz")))
  y <- read.delim(file.path(long,"counts",paste0(sample,".tsv")))
  stopifnot(!anyDuplicated(x$GeneID),!anyDuplicated(y$GeneID),setequal(x$GeneID,y$GeneID))
  y <- y[match(x$GeneID,y$GeneID), ]
  wrong <- sapply(names(y)[-1],function(column) sum(x[[column]] != y[[column]]))
  control <- read.delim(file.path("18_local_rna/tiles",paste0(sample,"_qc.tsv")))
  historical <- qc[qc$sample == sample,names(control)]
  stopifnot(all(as.character(control) == as.character(historical)))
  current <- readRDS(file.path("18_local_rna/tiles",paste0(sample,".rds")))
  previous <- read_npz(file.path(local,paste0(sample,".npz")))
  bad <- function(key) {
    a <- current[[key]]
    b <- previous[[key]]
    stopifnot(identical(dim(a),dim(b)))
    if (any(a != b)) {
      first <- which(a != b,arr.ind = TRUE)[1, ]
      print(list(key = key,index = first,observed = a[matrix(first,1)],previous = b[matrix(first,1)]))
    }
    sum(a != b)
  }
  rows[[sample]] <- data.frame(sample,intervals = nrow(x),as.list(wrong),windows = nrow(current$n),
      count_errors = bad("n"),splice_errors = bad("j"),base_errors = bad("b"))
}
tab <- do.call(rbind,rows)
print(tab)
suffix <- if (nzchar(one)) paste0("_",one) else ""
write.table(tab,paste0("verification/rna/fragment_inputs",suffix,".tsv"),
            sep = "\t",row.names = FALSE,quote = FALSE)
stopifnot(all(tab[setdiff(names(tab),c("sample","intervals","windows"))] == 0))
