# 66_noncg/section_66n1_GST_fragments.R
# How many independent genomic fragments support each GST track?
# Unit  one proper primary pair on a mouse autosome
# Inputs  30 original GST BAMs and the 02b signal catalog
# Outputs  66_noncg/fragments/{track}.h5 and {track}.rds
# Working directory  research/R. Rscript 66_noncg/section_66n1_GST_fragments.R
# Use NONCG_GST_TRACKS to restrict the work to comma-separated library IDs.

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/GST_fragments.R")
setDTthreads(1L)
dir.create(gst_fragment_dir,showWarnings = FALSE)
catalog <- gst_files(gst_catalog())
fai <- fread(file.path(Sys.getenv("WORK","/data2/codex/work"),"reference_data/mm10.fa.fai"),header = FALSE)
sizes <- fai[match(gst_chromosomes,V1),V2]
chunk <- 500000L
fields <- ScanBamParam(what = c("flag","rname","pos","mrnm","mpos","isize","mapq"))
h5 <- reticulate::import("h5py",convert = FALSE)
os <- reticulate::import("os",convert = FALSE)
print(catalog[,.N,by = .(stage,batch,condition,role)])

# 66n1.1  Decode the first observed alignments before filtering
# Secondary and supplementary flags are counted together independently
# of chromosome. The code in GST_fragments.R records both mate signs.
first <- BamFile(catalog$path[1],index = character(),yieldSize = chunk)
open(first)
example <- scanBam(first,param = fields)[[1]]
close(first)
sample <- decode_fragments(example,sizes)
print(sample$counts)
print(sample$records[1:4])
rm(example,sample)

# 66n1.2  Sort once per chromosome. A chunk may cross a boundary or a
# chromosome may span several chunks. Keep the final partial group until
# the next chunk confirms the boundary. No BAM index is created.
index_library <- function(path,id) {
    input <- BamFile(path,index = character(),yieldSize = chunk)
    open(input)
    on.exit(close(input))
    header <- scanBamHeader(path)[[1L]]
    stopifnot("SO:coordinate" %in% header$text[["@HD"]],
           all(header$targets[gst_chromosomes] == sizes))
    h <- h5$File(file.path(gst_fragment_dir,paste0(id,".h5")),"w")
    on.exit(h$close(),add = TRUE)
    report <- NULL
    histogram <- integer(1001L)
    unique_count <- 0L
    low <- duplicate <- large <- 0L
    pending <- data.table()
    processed <- integer()
    probes <- data.table()
    repeat {
        x <- scanBam(input,param = fields)[[1]]
        last <- !length(x$flag)
        if (last) {
            records <- pending
        } else {
            extracted <- decode_fragments(x,sizes)
            if (is.null(report)) report <- extracted$counts else report <- report + extracted$counts
            rows <- extracted$records
            if (nrow(probes) < 4096L) probes <- rbind(probes,head(rows,4096L-nrow(probes)))
            histogram <- histogram + tabulate(pmin.int(rows$span,1000L)+1L,1001L)
            low <- low + sum(rows$quality < 30L)
            large <- large + sum(rows$span > 500L)
            duplicate <- duplicate + sum(rows$dup)
            records <- rbind(pending,rows)
        }
        ids <- unique(records$chrom)
        retain <- if (last) integer() else tail(ids,1L)
        for (code in setdiff(ids,retain)) {
            stopifnot(!code %in% processed)
            processed <- c(processed,code)
            unique_count <- unique_count + save_fragment_group(h,gst_chromosomes[code],records[chrom == code])
        }
        if (last) break
        pending <- records[chrom %in% retain]
    }
    stopifnot(setequal(processed,1:19),nrow(probes) == 4096L,report["positive_tlen"] == report["negative_tlen"],
             report["n1"] == report["n2"],2L*report["n1"] == report["proper_autosomal"],
             sum(histogram) == report["positive_tlen"])
    # The earlier index stores the lower middle length of an even sample.
    midpoint <- (sum(histogram)+1L) %/% 2L
    length_median <- which(cumsum(histogram) >= midpoint)[1L]-1L
    result <- cbind(data.table(track = id,path,size = file.size(path),
              mtime_ns = reticulate::py_str(os$stat(path)$st_mtime_ns),low_mapq = low,
              bam_dup_flag = duplicate,gt500 = large,median_span = length_median,
              unique_fragments = unique_count),as.data.table(as.list(report)))
    saveRDS(list(report = result,histogram = histogram,first = probes),
                file.path(gst_fragment_dir,paste0(id,".rds")))
    print(result[,.(track,all,proper_autosomal,positive_tlen,unique_fragments,median_span,low_mapq)])
}
for (i in seq_len(nrow(catalog))) {
    id <- catalog$track[i]
    cat("Reading",id,"\n")
    index_library(catalog$path[i],id)
    cat("Saved",id,"in",gst_fragment_dir,"\n")
    invisible(gc(FALSE))
}
