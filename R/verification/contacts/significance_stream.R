# Columnar TSV decoder for the large gzip archives. The consumer requests
# exactly the rows in each previously regenerated 39p3 pixel group. No
# original score determines whether a row is retained for checking.
significance_stream <- function(path,bins,resolution = 100000L) {
    pa <- reticulate::import("pyarrow",convert = FALSE)
    csv <- reticulate::import("pyarrow.csv",convert = FALSE)
    pa$set_cpu_count(1L)
    pa$set_io_thread_count(1L)
    code <- pa$dictionary(pa$int32(),pa$string())
    types <- reticulate::dict(chr1=code,chr2=code,fragmentMid1=pa$int32(),
                              fragmentMid2=pa$int32(),contactCount=pa$int32())
    reader <- csv$open_csv(path,read_options=csv$ReadOptions(use_threads=FALSE,block_size=32000000L),
              parse_options=csv$ParseOptions(delimiter="\t"),convert_options=csv$ConvertOptions(column_types=types))
    offsets <- bins[,.(first = bin_id[1L]),by = chrom]
    read_record <- function() {
        z <- reader$read_next_batch()
        vector <- function(field) array_from_file(z$column(field)$to_numpy(zero_copy_only=FALSE))
        locate <- function(side) {
            words <- z$column(paste0("chr",side))
            labels <- as.character(reticulate::py_to_r(words$dictionary$to_pylist()))
            start <- offsets$first[match(labels,offsets$chrom)]
            position <- array_from_file(words$indices$to_numpy())+1L
            mid <- vector(paste0("fragmentMid",side))
            i <- start[position]+mid%/%resolution+1L
            stopifnot(!anyNA(i),all(bins$mid[i]==mid))
            i
        }
        data.table(i=locate(1L),j=locate(2L),count=vector("contactCount"),
                   p=vector("p-value"),q=vector("q-value"),left=vector("bias1"),
                   right=vector("bias2"),expected=vector("ExpCC"))
    }
    rest <- NULL
    pull <- function(n) {
        if (!n) return(NULL)
        chunks <- list()
        while (n>0) {
            if (is.null(rest)) rest <<- read_record()
            r <- nrow(rest)
            if (r>n) {
                chunks[[length(chunks)+1L]] <- rest[seq_len(n)]
                rest <<- rest[(n+1L):r]
            } else {
                chunks[[length(chunks)+1L]] <- rest
                rest <<- NULL
            }
            n <- n-r
        }
        rbindlist(chunks)
    }
    finish <- function() {
        stopifnot(is.null(rest))
        last <- tryCatch(reader$read_next_batch(),error = function(e) e)
        reader$close()
        if (!inherits(last,"python.builtin.StopIteration")) stop("Expected the last batch. Found ",class(last)[1L])
        TRUE
    }
    list(pull = pull,finish = finish,close = function() reader$close())
}
