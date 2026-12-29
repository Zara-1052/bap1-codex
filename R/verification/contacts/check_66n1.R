# Rscript verification/contacts/check_66n1.R
# Require the complete position, span, quality and duplicate-decision
# vectors in every chromosome to be identical. Recheck the first 4096
# fragments using a second BAM decoder on an unfiltered prefix.
source("verification/contacts/compare.R")
source("66_noncg/GST_fragments.R")
catalog <- gst_files(gst_catalog())
prior <- "/data2/codex/work/retained/noncg/fragments"
old <- "../investigations/noncg/results"
h5 <- reticulate::import("h5py",convert = FALSE)
prefix <- reticulate::py_run_string("
def raw_prefix(path):
    import pysam, numpy, itertools
    with pysam.AlignmentFile(path,'rb',require_index=False) as f:
        a = [(r.flag,r.reference_id,r.next_reference_id,r.reference_start,r.next_reference_start,
              r.template_length,r.mapping_quality) for r in itertools.islice(f.fetch(until_eof=True),50000)]
        return numpy.asarray(a,dtype='int32'), list(f.references)
",local = TRUE,convert = FALSE)
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
qc <- fread(file.path(old,"GST_bam_qc.tsv"),integer64 = "character")
lengths <- fread(file.path(old,"GST_length_distribution.tsv.gz"))
eligible <- setdiff(names(qc),c("cpp_sha","script_sha"))
check_prefix <- function(path,probes) {
    x <- prefix$raw_prefix(path)
    records <- array_from_file(x[[0L]])
    refs <- unlist(reticulate::py_to_r(x[[1L]]))
    # Convert unknown or unmapped references without losing any rows.
    chrom <- c(NA_integer_,match(refs,gst_chromosomes))[records[,2]+2L]
    use <- which(bitwAnd(records[,1],3L) == 3L & bitwAnd(records[,1],2316L) == 0L &
           records[,2] == records[,3] & records[,6] > 0L & !is.na(chrom))
    i <- head(use,4096L)
    direct <- data.table(start = pmin(records[i,4],records[i,5]),span = records[i,6],chrom = chrom[i],
           quality = records[i,7],dup = bitwAnd(records[i,1],1024L) != 0L)
    check_columns(probes,direct,"independent prefix")
}
reports <- tests <- list()
for (id in catalog$track) {
    entry <- readRDS(file.path(gst_fragment_dir,paste0(id,".rds")))
    reports[[id]] <- entry$report
    tests[[paste(id,"prefix")]] <- check_prefix(entry$report$path,entry$first)[,stage := paste(id,"prefix")]
    stopifnot(all(lengths[track == id][order(bp)]$fragments == entry$histogram))
    f <- h5$File(file.path(gst_fragment_dir,paste0(id,".h5")),"r")
    g <- h5$File(file.path(prior,paste0(id,".h5")),"r")
    for (ch in gst_chromosomes) {
        a <- read_fragment_group(f,ch)
        b <- read_fragment_group(g,ch)
        tests[[paste(id,ch)]] <- check_columns(as.data.table(a),as.data.table(b),paste(id,ch))
    }
    f$close()
    g$close()
    cat("Compared",id,"at all autosomal coordinates\n")
    invisible(gc(FALSE))
}
tests$qc <- check_columns(rbindlist(reports),qc[track %in% catalog$track],"BAM QC","track",fields = eligible)
write_comparisons(tests,paste0("66n1",tag,".tsv"))
