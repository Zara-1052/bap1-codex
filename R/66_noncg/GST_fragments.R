# Which aligned reads represent a positive-length GST fragment?
# Read raw BAM coordinates with Rsamtools and make every cut in R.
source("shared/formats.R")
gst_chromosomes <- paste0("chr",1:19)
gst_fragment_dir <- "66_noncg/fragments"
gst_catalog <- function() {
    folder <- Sys.getenv("GST_BAM_DIR","/data2/rs_256/workdir/aligned.aug10/sorted")
    catalog <- data.table::fread("02_chromatin_signals/tables/chromatin_tracks.tsv",
                        colClasses = c(batch = "character"))
    d <- catalog[mark == "gst"]
    file <- sub("^sorted_","",sub("_norm_rnorm[.]bw$","",basename(d$relative)))
    stopifnot(all(endsWith(file,"aligned_reads.bam")),all(startsWith(file,paste0(d$batch,"_"))),
              all(vapply(seq_along(file),function(i)
                    grepl(paste0("_",d$condition[i],d$replicate[i],"_"),file[i],fixed = TRUE),TRUE)))
    d[, path := file.path(folder,file)]
    missing <- d[!file.exists(path)]
    if (nrow(missing)) { print(missing[1]); stop("Missing GST alignments") }
    stopifnot(nrow(d) == 30L,!anyDuplicated(d$path),!anyDuplicated(d$track))
    d
}
gst_files <- function(d) {
    ids <- strsplit(Sys.getenv("NONCG_GST_TRACKS",""),",",fixed = TRUE)[[1L]]
    if (length(ids)) {
        stopifnot(all(ids %in% d$track),!anyDuplicated(ids))
        d <- d[match(ids,track)]
    }
    d
}

# Require primary, mapped, proper pairs on one autosome. A positive
# template length determines which end contributes the fragment and MAPQ.
decode_fragments <- function(x,sizes) {
    flag <- x$flag
    bit <- function(mask) bitwAnd(flag,mask) != 0L
    secondary <- bit(0x100L) | bit(0x800L)
    chromosome <- match(as.character(x$rname),gst_chromosomes)
    use <- which(!secondary & !is.na(chromosome) & bit(1L) & bit(2L) &
                 !bit(4L) & !bit(8L) & as.character(x$rname) == as.character(x$mrnm))
    span <- x$isize[use]
    summary <- c(all = length(flag),proper_autosomal = length(use),positive_tlen = sum(span > 0L),
            negative_tlen = sum(span < 0L),zero_tlen = sum(span == 0L),secondary_supp = sum(secondary),
            n1 = sum(bit(64L)[use]),n2 = sum(bit(128L)[use]))
    i <- use[span > 0L]
    # Both Rsamtools positions are one-based. Store the left boundary
    # in zero-based coordinates and derive the last base as start+span-1.
    first <- x$pos[i]-1L
    second <- x$mpos[i]-1L
    d <- data.table::data.table(start = pmin(first,second),span = x$isize[i],chrom = chromosome[i],
                              quality = as.integer(x$mapq[i]),dup = bit(1024L)[i])
    bad <- d[start < 0L | span > 1000000L | start + span > sizes[chrom]]
    if (nrow(bad)) { print(bad[1]); stop("Invalid template span") }
    list(records = d,counts = c(summary,inverted = sum(first > second)))
}

# Compress only the sorted observations. Duplicates are defined by both
# endpoints. Keep their MAPQ values and which one is first after sorting.
save_fragment_group <- function(file,chromosome,fragments) {
    np <- reticulate::import("numpy",convert = FALSE)
    data.table::setorder(fragments,start,span,-quality)
    keep <- !duplicated(fragments,by = c("start","span"))
    g <- file$create_group(chromosome)
    save <- function(name,data,dtype) {
        g$create_dataset(name,data = np$asarray(data,dtype = dtype),compression = "gzip",
               compression_opts = 1L,shuffle = TRUE)
    }
    save("start",fragments$start,"int32")
    save("length",fragments$span,"int32")
    save("mapq",fragments$quality,"uint8")
    save("unique",keep,"bool")
    sum(keep)
}
read_fragment_group <- function(f,ch) {
    np <- reticulate::import("numpy",convert = FALSE)
    fields <- c("start","length","mapq","unique")
    setNames(lapply(fields,function(field) array_from_file(np$asarray(f[[paste(ch,field,sep = "/")]]))),fields)
}
