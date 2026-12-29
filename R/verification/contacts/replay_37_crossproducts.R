# Rscript verification/contacts/replay_37_crossproducts.R
# Independently replay chromosome blocks implicated in 19e decimal
# boundary differences. Use 37d masks and fresh Cooler pixels. Do not
# overwrite either the analysis data or the original comparison data.
source("verification/contacts/compare.R")
source("37_nuclear/trans_counts.R")
suppressPackageStartupMessages(library(Matrix))
setDTthreads(1L)
np <- reticulate::import("numpy", convert = FALSE)
out <- "37_nuclear/tables"
source("verification/contacts/rebuilt_references.R")
old <- reference_directory(37)
reader <- reticulate::import("pandas", convert = FALSE)
subset <- Sys.getenv("HIC_TRACE_STUDY","")
name <- if(nzchar(subset)) paste0("37_to_19_",subset,".tsv") else "37_to_19.tsv"
source_rows <- as.data.table(reticulate::py_to_r(reader$read_csv(
                  file.path("verification/contacts/rebuilt",name),sep="\t",float_precision="round_trip")))
targets <- unique(source_rows[, .(study,sample)])
stopifnot(nrow(targets)>0L)
if(nzchar(subset)) stopifnot(all(targets$study==subset))
filename <- if (nzchar(subset)) paste0("37_products_", subset, ".tsv") else "37_products.tsv"

# The source BLAS operated on a row-major matrix, transposing only the
# panel fractions. The independent R product uses the same numbers.
product <- function(x, y, transpose = FALSE) {
    a <- np$ascontiguousarray(x)
    b <- np$ascontiguousarray(y)
    array_from_file(np$matmul(if (transpose) a$T else a, b))
}

trace_library <- function(tag, id) {
    grid <- readRDS(file.path(out, paste0(tag, "_grid.rds")))
    selected <- source_rows[study == tag & sample == id]
    requested <- unique(match(selected$chrom, paste0("chr", 1:19)))
    method <- if (tag == "lab25") "raw" else "balanced"
    rows <- grid$bins
    code <- match(rows$chrom, paste0("chr", 1:19))
    eligible <- grid$chosen[, id]
    basis <- partner_basis(grid, id)
    w <- if (method == "raw") rep(1, nrow(rows)) else grid$weights[, id]
    # Called observations identify the affected genomic spans. Regenerate
    # the whole incident chromosome blocks to retain the reduction shape.
    # In the Me1 case the reference analysis uses raw counts. Read
    # those directly from the original 5 kb Cooler and coarsen both
    # endpoints by chromosome. Repeated entries in the resulting sparse
    # matrix are added before any weighting or matrix multiplication.
    if(tag=="lab25") {
        inputs <- fread(file.path(out,"lab25.tsv"))
        path <- inputs[paste(age,sample,sep="_")==id,source]
        resolution <- 5000L
    } else {
        path <- grid$sources$file[match(id,grid$sources$sample)]
        resolution <- grid$resolution
    }
    stopifnot(length(path)==1L)
    cat("Source",tag,id,path,resolution,"bp\n")
    file <- open_cooler(path)
    on.exit(file$close())
    idx <- cooler_index(file,resolution)
    coarse <- c(0L,cumsum(as.integer(ceiling(idx$lengths/grid$resolution))))
    step <- grid$resolution %/% resolution
    chromosomes <- ifelse(startsWith(idx$chromosomes,"chr"),idx$chromosomes,
                         paste0("chr",idx$chromosomes))
    stopifnot(all(rows$chrom==rep(chromosomes,diff(coarse))),
              all(rows$start==(sequence(diff(coarse))-1L)*grid$resolution))
    lookup <- rep(head(coarse,-1L),diff(idx$offsets))+
              (sequence(diff(idx$offsets))-1L)%/%step + 1L
    stopifnot(all(sort(unique(lookup))==seq_len(nrow(rows))))
    margins <- matrix(0, nrow(rows), 19L)
    original <- rerun <- array(0, dim = c(19,19,14,14))
    last_target <- max(which(code %in% requested))
    for (a in seq_along(idx$chromosomes)) {
        start <- coarse[a] + 1L
        end <- coarse[a + 1L]
        k <- code[start]
        if (start > last_target || is.na(k)) next
        # The left endpoint is in [start,end]. Use stored row pointers,
        # then restrict the right endpoint to a later chromosome.
        begin <- idx$first_pixel[idx$offsets[a]+1L]
        after <- idx$first_pixel[idx$offsets[a+1L]+1L]
        j <- lookup[as.integer(cooler_values(file[["pixels/bin2_id"]],begin,after))+1L]
        choose <- eligible & (k %in% requested | code %in% requested)
        use <- which(j > end & choose[j])
        if (!length(use)) next
        i <- lookup[as.integer(cooler_values(file[["pixels/bin1_id"]],begin,after)[use])+1L]
        count <- as.numeric(cooler_values(file[["pixels/count"]], begin, after)[use])
        j <- j[use]
        ok <- which(eligible[i])
        i <- i[ok]
        j <- j[ok]
        count <- count[ok]
        here <- start:end
        values <- count * w[i] * w[j]
        x <- Matrix::sparseMatrix(i = i - start + 1L, j = j, x = values, dims = c(length(here), nrow(rows)))
        back <- as.matrix(Matrix::crossprod(x, basis$sparse[here, ]))
        if (k %in% requested) {
            margins[here, ] <- margins[here, ] + as.matrix(x %*% basis$incidence)
        }
        margins[, k] <- margins[, k] + back[, "all"]
        for (other in unique(code[j])) {
            right <- basis$ids[[other]]
            partner <- basis$q[right, ]
            observed <- back[right, ]
            r <- crossprod(partner, observed)
            former <- product(partner, observed, transpose = TRUE)
            rerun[other, k, , ] <- r
            rerun[k, other, , ] <- t(r)
            original[other, k, , ] <- former
            original[k, other, , ] <- t(former)
        }
    }
    # Only after the two reconstructions compare them against the two
    # saved block arrays. Require exact equality for every retained cell.
    ref <- read_npz(file.path(old, tag, paste0(id, ".npz")))
    local <- readRDS(file.path(out, "network", tag, paste0(id, "_blocks.rds")))
    ok <- selected[, .(study, sample, gene, gid, chrom, start, end, target, raw_conditional, prior_cond)]
    results <- list()
    for (k in requested) {
        target <- basis$ids[[k]]
        chr <- paste0("chr", k)
        trial <- ok[chrom == chr]
        col <- match(trial$target, local$names)
        ix <- match(trial$start, rows$start[target])
        row <- margins[target, , drop = FALSE]
        proportions <- function(mat) {
            m <- mat[k, , 14L, ]
            outside <- seq_len(19L) != k
            m[outside, ] <- m[outside, ] / mat[k, outside, 14L, 14L]
            m
        }
        r_kernel <- proportions(rerun)
        old_kernel <- proportions(original)
        m <- cbind(ix, col)
        direct <- (row %*% r_kernel)[m]
        alternate <- product(row, old_kernel)[m]
        first <- product(row, r_kernel)[m]
        trial[, c("stage1_block_shift", "stage2_conditional_shift") := list(first - alternate, direct - first)]
        trial[, c("current_exact", "prior_exact") := list(direct == raw_conditional, alternate == prior_cond)]
        trial[, block_current_error := max(abs(rerun[k,,,] - local[[method]][k,,,]))]
        trial[, block_prior_error := max(abs(original[k,,,] - ref[[method]][k,,,]))]
        trial[, block_changed_cells := sum(original[k,,,] != rerun[k,,,])]
        trial[, block_max_change := max(abs(original[k,,,] - rerun[k,,,]))]
        results[[chr]] <- trial
    }
    rbindlist(results)
}
traces <- list()
for (t in seq_len(nrow(targets))) {
    tag <- targets$study[t]
    id <- targets$sample[t]
    traces[[id]] <- trace_library(tag, id)
    print(traces[[id]][, .(n = .N, current = sum(current_exact), archived = sum(prior_exact),
                             map_max = max(block_current_error), prior_max = max(block_prior_error)), by = gene])
    write_precise(rbindlist(traces), file.path("verification/contacts/rebuilt", filename))
    cat("Saved", tag, id, "incident block checks\n")
}
final <- rbindlist(traces)
stopifnot(all(final$current_exact), all(final$prior_exact), all(final$block_current_error == 0),
          all(final$block_prior_error == 0))
