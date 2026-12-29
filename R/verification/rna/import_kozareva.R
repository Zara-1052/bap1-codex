# From research/R run   Rscript verification/rna/import_kozareva.R
# Preserve the earliest retained adult atlas products as ordinary local
# inputs. The GEO archive is unavailable. Never represent these files as
# regenerated raw observations. Chapter 15d reconstructs metadata and labels.
source_dir <- "/data2/codex/work/scratch/cell_identity"
out <- "15_cell_identity/inputs"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
paths <- file.path(source_dir,c("cb_adult_mouse_barcodes.txt","cb_adult_mouse_genes.txt",
                                "agg","observed","cells","key"))
stopifnot(all(file.exists(paths)))
hash <- function(f) strsplit(system2("sha256sum",shQuote(f),stdout = TRUE)," +")[[1]][1]
receipts <- data.frame(input = basename(paths),bytes = file.size(paths),
                       sha256 = unname(vapply(paths,hash,character(1))))
write.table(receipts,file.path(out,"retained_atlas.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)
barcodes <- readLines(paths[1])
genes <- readLines(paths[2])
stopifnot(length(barcodes) == 611034L,length(genes) == 24409L)
n_group <- file.size(paths[3]) / (4 * 2 * length(genes))
stopifnot(n_group == floor(n_group))
connection <- file(paths[3],"rb")
counts <- readBin(connection,integer(),n = length(genes)*n_group*2,size = 4L,endian = "little")
close(connection)
stopifnot(length(counts) == length(genes)*n_group*2L,all(counts >= 0))
dim(counts) <- c(length(genes),n_group,2L)
dimnames(counts) <- list(genes,NULL,c("umi","detection"))
qc <- read.delim(paths[4],header = FALSE,col.names = c("nUMI","nGene"))
targeted <- read.table(paths[5],header = FALSE,col.names = c("gene","ix","umi"))
key <- scan(paths[6],integer(),quiet = TRUE)
saveRDS(list(barcodes = barcodes,genes = genes),file.path(out,"atlas_labels.rds"))
saveRDS(list(counts = counts,qc = qc),file.path(out,"atlas_aggregate.rds"))
saveRDS(targeted,file.path(out,"atlas_targeted.rds"))
saveRDS(key,"verification/rna/kozareva_original_key.rds")
print(receipts)
cat("Supplied",n_group,"groups and",nrow(targeted),"nonzero entries in nine genes\n")
