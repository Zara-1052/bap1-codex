# 15_cell_identity/atlas_matrix.R
# Optional raw matrix route for the original adult atlas. No network access.
# Chapter 15d uses supplied aggregate counts when the raw archive is absent.
# An extracted coordinate file may also be a readable connection used for
# the sparse-record check in verification/rna/check_15d_sparse.R.

# Stream coordinate records in nucleus-major order. For each gene and
# assigned group sum UMIs AND the number of positive cells, retaining the
# per-cell totals for a separate comparison with the authors' metadata.
sum_atlas <- function(stream,genes,key,dimensions,chunk = 1000000L,targets = NULL) {
  signature <- readLines(stream,n = 1L)
  size <- scan(text = readLines(stream,n = 1L),what = numeric(),quiet = TRUE)
  stopifnot(identical(signature,"%%MatrixMarket matrix coordinate integer general"),
            length(size) == 3L,all(size == dimensions),size[1] == length(genes),size[2] == length(key))
  group_count <- max(key)+1L
  counts <- array(0L,dim = c(length(genes),group_count,2),
                  dimnames = list(genes,NULL,c("umi","detection")))
  cells <- matrix(0L,length(key),2,dimnames = list(NULL,c("nUMI","nGene")))
  read <- 0
  last_cell <- last_gene <- 0L
  target_rows <- list()
  while (read < size[3]) {
    lines <- readLines(stream,n = min(chunk,size[3]-read))
    if (!length(lines)) stop("Truncated sparse input at record ",read)
    x <- data.table::fread(text = paste0(paste(lines,collapse = "\n"),"\n"),sep = " ",
      header = FALSE,col.names = c("gene","cell","umi"),data.table = FALSE,nThread = 1)
    stopifnot(nrow(x) == length(lines),all(x$gene >= 1L & x$gene <= size[1]),
              all(x$cell >= 1L & x$cell <= size[2]),all(x$umi > 0 & x$umi == trunc(x$umi)))
    # Repeated coordinates or a missing nucleus would invalidate the
    # interpretation of each nonzero entry as one detection.
    cell_step <- diff(c(last_cell,x$cell))
    gene_step <- diff(c(last_gene,x$gene))
    if (any(cell_step < 0L | cell_step > 1L | (cell_step == 0L & gene_step <= 0L))) {
      stop("Unordered or duplicated records after ",read)
    }
    last_cell <- tail(x$cell,1)
    last_gene <- tail(x$gene,1)
    measurements <- cbind(umi = x$umi,detection = 1L)
    by_cell <- rowsum(measurements,x$cell,reorder = FALSE)
    cell_index <- as.integer(rownames(by_cell))
    cells[cell_index, ] <- cells[cell_index, ] + by_cell
    # Gene varies fastest, group second. For a zero-based group k the
    # 1-based linear index of gene i is i + k times the number of genes.
    slot <- x$gene + key[x$cell] * length(genes)
    sums <- rowsum(measurements,slot,reorder = FALSE)
    index <- as.integer(rownames(sums))
    counts[index] <- counts[index] + sums[,1]
    detected <- index + length(genes) * group_count
    counts[detected] <- counts[detected] + sums[,2]
    if (length(targets)) {
      selected <- x$gene %in% match(targets,genes)
      if (any(selected)) target_rows[[length(target_rows)+1L]] <- data.frame(
        gene = genes[x$gene[selected]],ix = x$cell[selected],umi = x$umi[selected])
    }
    read <- read + nrow(x)
  }
  stopifnot(last_cell == size[2],!length(readLines(stream,n = 1L)),!anyNA(counts),!anyNA(cells))
  list(counts = counts,qc = as.data.frame(cells),targeted = do.call(rbind,target_rows))
}

# Unpack named members only. The recorded archive hash pins the input.
atlas_labels <- function(archive) {
  hash <- strsplit(system2("sha256sum",shQuote(archive),stdout = TRUE)," +")[[1]][1]
  stopifnot(hash == "8b429d181c31e5da88c5eafb081b4946f340fd9580d1c986bbcdb505eacf9a5d")
  read_member <- function(filename) {
    command <- paste("tar -Oxzf",shQuote(archive),filename)
    stream <- pipe(command,"rt")
    on.exit(close(stream))
    readLines(stream)
  }
  list(barcodes = read_member("cb_adult_mouse_barcodes.txt"),genes = read_member("cb_adult_mouse_genes.txt"))
}
atlas_counts <- function(archive,genes,key,targets = NULL) {
  command <- paste("tar -Oxzf",shQuote(archive),"cb_adult_mouse.mtx.gz | gzip -dc")
  stream <- pipe(command,"rt")
  on.exit(close(stream))
  sum_atlas(stream,genes,key,c(24409,611034,1026400102),targets = targets)
}
