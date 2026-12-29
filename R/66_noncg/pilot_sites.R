# 66_noncg/pilot_sites.R
# Reconstruct a non-CG site from its reference base and two neighbors.
source("shared/measurements.R")
pilot_mice <- c("ctrl_3139","ctrl_3200","mut_3201","mut_3391")
pilot_tracks <- c(paste0("emseq_", pilot_mice), paste0("wgbs_", pilot_mice))
nucleotides <- c("A","C","G","T")
context_labels <- c(paste0("C", rep(nucleotides, each = 4L), nucleotides), "other")
context_codes <- setdiff(0:15, 8:11)
context_names <- context_labels[context_codes + 1L]
# DNAString stores one bit per allowed nucleotide. Treat ambiguity codes
# as missing. Reserve the original zero-based code 16 for other contexts.
base_code <- rep(NA_integer_, 256)
base_code[1L + c(1L,2L,4L,8L)] <- 0:3
padded_reference <- function(sequence) {
    pad <- as.raw(c(15L, 15L))
    c(pad, as.raw(sequence), pad)
}
context_at <- function(reference, position) {
    # position is zero-based, plus two padding bases and one for R.
    i <- position + 3L
    base <- function(k) base_code[as.integer(reference[k]) + 1L]
    center <- base(i)
    reverse <- !is.na(center) & center == 2L
    direction <- ifelse(reverse, -1L, 1L)
    first <- base(i + direction)
    second <- base(i + 2L * direction)
    first[reverse] <- 3L - first[reverse]
    second[reverse] <- 3L - second[reverse]
    code <- 4L * first + second
    code[!center %in% c(1L,2L) | is.na(code) | first == 2L] <- 16L
    code
}
# Independent check using actual DNA strings instead of encoded bases.
direct_context <- function(sequence, position) {
    n <- length(sequence)
    vapply(position, function(p) {
        base <- as.character(Biostrings::subseq(sequence, start = p + 1L, width = 1L))
        if (base == "C" && p + 3L <= n) {
            triplet <- Biostrings::subseq(sequence, start = p + 1L, width = 3L)
        } else if (base == "G" && p >= 2L) {
            triplet <- Biostrings::reverseComplement(Biostrings::subseq(sequence, start = p - 1L, width = 3L))
        } else return(16L)
        code <- match(as.character(triplet), context_labels, nomatch = 17L) - 1L
        if (code %in% context_codes) code else 16L
    }, 1L)
}
# Source export logs distinguish library order from lexical chromosome
# order. Some lines have a warning between the label and site count.
site_log <- function(path, mouse, method) {
    lines <- readLines(path, warn = FALSE)
    stopifnot(any(grepl(paste0("Complete: ", mouse), lines, fixed = TRUE)))
    total <- as.numeric(gsub(",", "", sub("Sites: ", "", grep("^Sites: ", lines, value = TRUE))))
    counts <- NULL
    if (method == "wgbs") {
        ids <- grep("^ +chr[0-9XYM]+[.]{3} ", lines)
        labels <- sub("^ +(chr[0-9XYM]+)[.]{3} .*", "\\1", lines[ids])
        numbers <- sub("^ +chr[0-9XYM]+[.]{3} ", "", lines[ids])
        warning <- !grepl("^[0-9]+ sites", numbers)
        numbers[warning] <- lines[ids[warning] + 1L]
        counts <- setNames(as.numeric(sub(" sites.*", "", numbers)), labels)
        stopifnot(length(counts) == 22L, !anyNA(counts), !anyDuplicated(labels), sum(counts) == total)
    }
    list(total = total, chromosomes = counts)
}
# UCSC emits a run when adjacent observations have the same fraction.
# Turn these zero-based half-open runs back into individual base records.
ucsc_runs <- function(path, chromosome, size, executable) {
    command <- c(executable, paste0("-udcDir=", tempdir()), paste0("-chrom=",chromosome), path, "stdout")
    d <- data.table::fread(cmd = paste(shQuote(command), collapse = " "), header = FALSE,
                           col.names = c("chrom", "start", "end", "value"), showProgress = FALSE)
    stopifnot(nrow(d) > 0L, all(d$chrom == chromosome), all(d$start >= 0 & d$end <= size),
              all(d$end > d$start), all(tail(d$start, -1L) >= head(d$end, -1L)), all(is.finite(d$value)))
    d[, value := float32(value)]
    d
}
expand_runs <- function(d, left, right) {
    first <- findInterval(left, d$end) + 1L
    last <- findInterval(right, d$start, left.open = TRUE)
    if (first > last) return(list(p = integer(), v = numeric()))
    take <- first:last
    starts <- pmax(left, d$start[take])
    widths <- pmin(right, d$end[take]) - starts
    stopifnot(all(widths > 0))
    list(p = as.integer(rep(starts, widths) + sequence(widths) - 1L), v = rep(d$value[take], widths))
}
# Store zero-based positions as integers, context codes as unsigned bytes
# and source fractions at the track's native single precision.
write_pilot_sites <- function(path, p, c, v) {
    np <- reticulate::import("numpy", convert = FALSE)
    output <- reticulate::import("h5py", convert = FALSE)$File(path, "w")
    on.exit(output$close())
    for (key in base::c("p","c","v")) {
        dtype <- switch(key, p = "int32", c = "uint8", v = "float32")
        output$create_dataset(key, data = np$asarray(get(key), dtype = dtype),
                compression = "gzip", compression_opts = 1L, shuffle = TRUE, chunks = reticulate::tuple(262144L))
    }
    invisible(path)
}
read_pilot_sites <- function(chromosome, track, root = "66_noncg/sites") {
    path <- file.path(root, chromosome, paste0(track, ".h5"))
    f <- reticulate::import("h5py", convert = FALSE)$File(path, "r")
    on.exit(f$close())
    np <- reticulate::import("numpy", convert = FALSE)
    list(p = array_from_file(np$asarray(f[["p"]])), c = array_from_file(np$asarray(f[["c"]])),
         v = array_from_file(np$asarray(f[["v"]])))
}
