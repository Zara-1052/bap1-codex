# From research/R run   Rscript verification/rna/check_15d_sparse.R
# Stress the R streaming code on real retained sparse entries. Only nine
# genes and nuclei with at least one retained observation can be checked.
source("15_cell_identity/atlas_matrix.R")
input <- "15_cell_identity/inputs"
all_genes <- readRDS(file.path(input,"atlas_labels.rds"))$genes
direct <- readRDS(file.path(input,"atlas_targeted.rds"))
key <- readRDS("15_cell_identity/tables/adult_group_index.rds")
original <- readRDS(file.path(input,"atlas_aggregate.rds"))
genes <- intersect(all_genes,direct$gene)
cells <- sort(unique(direct$ix))
labels <- sort(unique(key[cells]))
group <- match(key[cells],labels)-1L
coordinates <- paste(match(direct$gene,genes),match(direct$ix,cells),direct$umi)
shape <- c(length(genes),length(cells),nrow(direct))
header <- c("%%MatrixMarket matrix coordinate integer general",paste(shape,collapse = " "))
stream <- textConnection(c(header,coordinates))
observed <- sum_atlas(stream,genes,group,shape,chunk = 12001L,targets = genes)
close(stream)
expected <- original$counts[genes,labels+1L, ]
stopifnot(all(observed$counts == expected),identical(observed$targeted$gene,direct$gene),
          identical(cells[observed$targeted$ix],direct$ix),all(observed$targeted$umi == direct$umi),
          sum(observed$qc$nGene) == nrow(direct),sum(observed$qc$nUMI) == sum(direct$umi))
cat("Targeted subset only. Checked",length(genes),"genes,",length(cells),"positive nuclei,",
    nrow(direct),"entries and",length(labels),"groups\n")
bad <- textConnection(c(header,coordinates[1],coordinates[1]))
result <- try(sum_atlas(bad,genes,group,shape,chunk = 12001L),silent = TRUE)
close(bad)
stopifnot(inherits(result,"try-error"))
cat("Repeated sparse coordinate rejected. Original GEO archive not present.\n")
