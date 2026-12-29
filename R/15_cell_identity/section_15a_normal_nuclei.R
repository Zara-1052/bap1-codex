# 15_cell_identity/section_15a_normal_nuclei.R
# How does an independent reference distinguish granule states and other nuclei?
# Unit    A nucleus with author-assigned identity, then a donor and cell group
# Input   Sepp et al. retained mouse H5AD with raw UMI counts
# Outputs 15_cell_identity/tables/sepp_* donor counts, membership and metadata
# From research/R in mariner_env run   Rscript 15_cell_identity/section_15a_normal_nuclei.R

suppressPackageStartupMessages({library(Matrix); library(dplyr)})
source("shared/formats.R")
path <- "/data2/codex/work/downloads/perturbation_rna/sepp_mouse.h5ad"
out <- "15_cell_identity/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
postnatal <- c("P0","P4","P7","P14","adult (9 weeks)")
states <- c("GCP","GC_diff_1","GC_diff_2","GC_defined")
chunk_size <- 3000L
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,name),num_threads = 1,na = "")
  cat(name,nrow(x),"rows\n")
}

# 15a.1  Read author categories and observation IDs in storage order
# h5py provides file access. The categorical codes are zero-based and -1
# indicates an absent label. Retain the source's "nan" string for that case.
hash <- strsplit(system2("sha256sum",shQuote(path),stdout = TRUE)," +")[[1]][1]
stopifnot(hash == "5b0ce6dec97e3c45deb36205000df564ce0c13c22fe35529309ea2723b76199b")
h5 <- reticulate::import("h5py",convert = FALSE)
np <- reticulate::import("numpy",convert = FALSE)
builtins <- reticulate::import_builtins(convert = FALSE)
h <- h5$File(path,"r")
dataset <- function(key) reticulate::py_get_item(h,key)
text_data <- function(key) as.vector(reticulate::py_to_r(np$asarray(dataset(key)$asstr())))
category <- function(key) {
  index <- as.integer(array_from_file(np$asarray(dataset(paste0(key,"/codes")))))
  labels <- text_data(paste0(key,"/categories"))
  stopifnot(all(index >= -1L & index < length(labels)))
  c("nan",labels)[index + 2L]
}
fields <- c("author_stage","batch","individual_id","donor_id","precisest_label",
            "dev_state","author_cell_type","assay","sex","tissue_fragment")
cells <- as.data.frame(setNames(lapply(paste0("obs/",fields),category),fields))
cells$index <- seq_len(nrow(cells))
genes <- data.frame(gid = text_data("var/_index"), symbol = category("var/feature_name"),
                    feature_type = category("var/feature_type"))
stopifnot(!anyDuplicated(genes$gid))
matrix_info <- dataset("X")$attrs
encoding <- reticulate::py_to_r(reticulate::py_get_item(matrix_info,"encoding-type"))
shape <- as.integer(reticulate::py_to_r(reticulate::py_get_item(matrix_info,"shape")))
stopifnot(encoding == "csr_matrix",identical(shape,c(nrow(cells),nrow(genes))))
print(table(cells$author_stage))
write_tsv(genes,"sepp_gene_annotation.tsv.gz")

# 15a.2  Define the independent granule and UBC reference groups
# Use individual_id rather than batch as the animal. The two P4 libraries
# SN038 and SN039 belong to the same animal. GC/UBC entries are ambiguous
# and excluded from the non-granule comparator, but remain in the atlas.
eligible <- filter(cells, author_stage %in% postnatal)
eligible$type <- ifelse(eligible$author_cell_type == "UBC",eligible$precisest_label,eligible$author_cell_type)
donors <- eligible %>% distinct(author_stage,individual_id) %>% arrange(author_stage,individual_id)
bulk_groups <- type_groups <- other_groups <- list()
bulk_members <- type_members <- other_members <- list()
for (i in seq_len(nrow(donors))) {
  age <- donors$author_stage[i]
  donor <- donors$individual_id[i]
  d <- filter(eligible,author_stage == age, individual_id == donor)
  gc <- filter(d,author_cell_type == "GC",dev_state %in% states)
  if (nrow(gc)) {
    stopifnot(n_distinct(gc$donor_id) == 1L,n_distinct(gc$sex) == 1L,n_distinct(gc$assay) == 1L)
    for (state in c("all_GC",sort(unique(gc$dev_state),method = "radix"))) {
      chosen <- if (state == "all_GC") gc else gc[gc$dev_state == state, ]
      label <- sprintf("sample_%03d",length(bulk_members)+1L)
      bulk_members[[label]] <- chosen$index
      bulk_groups[[label]] <- data.frame(sample = label,stage = age,state,donor,
         sex = gc$sex[1],assay = gc$assay[1],
         batches = paste(sort(unique(chosen$batch),method = "radix"),collapse = ";"),n_nuclei = nrow(chosen))
    }
  }
  other <- filter(d,!author_cell_type %in% c("GC","GC/UBC"))
  other_id <- paste0("other_",i)
  other_members[[other_id]] <- other$index
  other_groups[[other_id]] <- data.frame(sample = other_id,stage = age,donor,n_nuclei = nrow(other))
  for (cell in sort(unique(d$type),method = "radix")) {
    label <- paste0("s",length(type_members))
    type_members[[label]] <- d$index[d$type == cell]
    type_groups[[label]] <- data.frame(stage = age,donor,group = cell,sample = label,
                                       n_nuclei = length(type_members[[label]]))
  }
}
bulk <- bind_rows(bulk_groups)
types <- bind_rows(type_groups)
other <- bind_rows(other_groups)
print(filter(bulk,stage == "P4"))
print(filter(types,startsWith(group,"UBC")))
stopifnot(sum(types$n_nuclei) == nrow(eligible))

# 15a.3  Sum raw counts by group without treating cells as biological replicates
# X is cell-by-gene compressed by row. Construct the transposed gene-by-cell
# sparse matrix in R a block at a time. Each membership column represents
# a different count request. Only the cell-type columns partition all cells.
members <- c(bulk_members,other_members,type_members)
stopifnot(!anyDuplicated(names(members)))
membership <- sparseMatrix(i = unlist(members,use.names = FALSE),
                           j = rep(seq_along(members),lengths(members)),x = 1,
                           dims = c(nrow(cells),length(members)))
stopifnot(all(Matrix::colSums(membership) == lengths(members)))
counts <- matrix(0,nrow(genes),length(members),dimnames = list(genes$gid,names(members)))
row_pointer <- as.integer(array_from_file(np$asarray(dataset("X/indptr"))))
stopifnot(length(row_pointer) == nrow(cells)+1L,row_pointer[1] == 0L,!is.unsorted(row_pointer))
direct_total <- numeric(nrow(genes))
cell_totals <- numeric(nrow(cells))
for (first in seq.int(1L,nrow(cells),by = chunk_size)) {
  last <- min(nrow(cells),first+chunk_size-1L)
  rows <- first:last
  slice <- builtins$slice(row_pointer[first],row_pointer[last+1L])
  values <- as.numeric(reticulate::py_to_r(reticulate::py_get_item(dataset("X/data"),slice)))
  gene_index <- as.integer(reticulate::py_to_r(reticulate::py_get_item(dataset("X/indices"),slice)))
  stopifnot(all(is.finite(values)),all(values >= 0),all(values == trunc(values)))
  x <- sparseMatrix(i = gene_index,p = row_pointer[first:(last+1L)] - row_pointer[first],
                    x = values,dims = c(nrow(genes),length(rows)),index1 = FALSE)
  cell_totals[rows] <- Matrix::colSums(x)
  post <- cells$author_stage[rows] %in% postnatal
  if (any(post)) {
    direct_total <- direct_total + Matrix::rowSums(x[,post,drop = FALSE])
    use <- membership[rows, ,drop = FALSE]
    active <- which(Matrix::colSums(use) > 0)
    counts[,active] <- counts[,active,drop = FALSE] + as.matrix(x %*% use[,active,drop = FALSE])
  }
  cat(last,"of",nrow(cells),"nuclei decoded\n")
}
h$close()
stopifnot(all(rowSums(counts[,types$sample]) == direct_total),
          all(colSums(counts) == drop(t(membership) %*% cell_totals)))
bulk$total_counts <- colSums(counts[,bulk$sample])
types$n_counts <- colSums(counts[,types$sample])
other$total_counts <- colSums(counts[,other$sample])
write_tsv(bulk,"sepp_pseudobulk_samples.tsv")
write_tsv(data.frame(gid = genes$gid,counts[,bulk$sample]),"sepp_pseudobulk_counts.tsv.gz")
write_tsv(types,"sepp_groups.tsv")
write_tsv(data.frame(genes[c("gid","symbol")],counts[,types$sample]),"sepp_umi.tsv.gz")
write_tsv(other,"sepp_other_samples.tsv")
write_tsv(data.frame(gid = genes$gid,counts[,other$sample]),"sepp_other_counts.tsv.gz")
saveRDS(list(cells = cells, totals = cell_totals,members = members),file.path(out,"sepp_membership.rds"))
cat(sum(types$n_nuclei),"postnatal nuclei and",sum(types$n_counts),"UMIs accounted for\n")
