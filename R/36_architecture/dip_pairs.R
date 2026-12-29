# 36_architecture/dip_pairs.R
# Decode a single GSE246785 pairs member. Header positions are tab-separated
# base coordinates as deposited. Chromosome lengths must match our grid.
pairs_table <- function(text, grid) {
    expected <- unique(grid[, .(chrom, bases)])
    header <- paste(sprintf("#chromosome: %s %d", expected$chrom, expected$bases), collapse = "\n")
    fields <- "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n"
    stopifnot(grepl(header, text, fixed = TRUE), grepl(fields, text, fixed = TRUE))
    body <- strsplit(text, fields, fixed = TRUE)[[1L]][2L]
    x <- fread(text = body, sep = "\t", header = FALSE,
               col.names = c("id","chr1","pos1","chr2","pos2","strand1","strand2"))
    for (side in 1:2) {
        bp <- x[[paste0("pos", side)]]
        max_bp <- expected$bases[match(x[[paste0("chr", side)]], expected$chrom)]
        bad <- which(is.na(bp) | is.na(max_bp) | bp < 0 | bp > max_bp | x$id != ".")
        if (length(bad)) { print(x[bad[1]]); stop("Invalid Dip-C record") }
    }
    x
}

# One cell contributes counts to the pooled triangle, and a mean partner
# CpG fraction to each well-supported endpoint before mixing cells.
score_dip_pairs <- function(x, grid) {
    cis <- x$chr1 == x$chr2
    auto <- cis & x$chr1 %in% paste0("chr", 1:19)
    separation <- abs(x$pos2 - x$pos1)
    depth <- data.table(unisex = nrow(x), cis = sum(cis), cis_aut = sum(auto),
         cis10k = sum(auto & separation >= 10000L), cis10m = sum(auto & separation >= 10000000L))
    i <- megabase_index(x$chr1, x$pos1, grid)
    j <- megabase_index(x$chr2, x$pos2, grid)
    cells <- contact_cell(i, j)
    tally <- tabulate(cells, nrow(grid) * (nrow(grid) + 1L) / 2)
    stopifnot(sum(tally) == nrow(x))
    # Ignore self contacts for partner composition only. If the opposite
    # end lacks a sequence score this direction is uninformative. Keep the
    # other direction if the first endpoint does have sequence coverage.
    eligible <- i != j
    endpoint <- as.vector(rbind(i[eligible], j[eligible])) + 1L
    partner <- as.vector(rbind(j[eligible], i[eligible])) + 1L
    partner_cpg <- grid$cpg[partner]
    keep <- is.finite(partner_cpg)
    by_bin <- rowsum(cbind(count = rep(1, sum(keep)), total = partner_cpg[keep]),
                     endpoint[keep], reorder = FALSE)
    count <- total <- numeric(nrow(grid))
    row <- as.integer(rownames(by_bin))
    count[row] <- by_bin[, "count"]
    total[row] <- by_bin[, "total"]
    list(depth = depth, packed = tally, count = count, sum = total,
         color = ifelse(count > 0, total / count, NA_real_))
}

# The small original range request ends within a compressed second cell.
# Return all whole rows on that side of the cutoff, flagged as incomplete.
# Full archives use the streaming reader in 36b3.
read_pairs_prefix <- function(path) {
    zlib <- reticulate::import("zlib", convert = FALSE)
    io <- reticulate::import("io", convert = FALSE)
    tar <- reticulate::import("tarfile", convert = FALSE)
    builtins <- reticulate::import_builtins(convert = FALSE)
    file <- builtins$open(path, "rb")
    on.exit(file$close())
    raw <- zlib$decompressobj(31L)$decompress(file$read())
    stream <- io$BytesIO(raw)
    archive <- tar$open(fileobj = stream, mode = "r:")
    on.exit(archive$close(), add = TRUE)
    values <- list()
    repeat {
        member <- archive$`next`()
        if (reticulate::py_is_null_xptr(member) || inherits(member, "python.builtin.NoneType")) break
        if (!reticulate::py_to_r(member$isfile())) next
        name <- basename(reticulate::py_to_r(member$name))
        stream$seek(member$offset_data)
        # The inner file has concatenated gzip blocks. The end of the
        # first 65,280-byte decoded block is not the end of the cell.
        bytes <- stream$read(member$size)
        complete <- reticulate::py_to_r(builtins$len(bytes)) == reticulate::py_to_r(member$size)
        blocks <- list()
        while (reticulate::py_to_r(builtins$len(bytes)) > 0) {
            gzip <- zlib$decompressobj(31L)
            blocks[[length(blocks) + 1L]] <- reticulate::py_to_r(gzip$decompress(bytes)$decode("utf-8"))
            bytes <- gzip$unused_data
        }
        text <- paste0(unlist(blocks), collapse = "")
        complete <- complete && reticulate::py_to_r(gzip$eof)
        if (!complete) text <- sub("[^\n]*$", "", text)
        values[[name]] <- list(text = text, complete = complete)
        if (!complete) break
    }
    values
}
