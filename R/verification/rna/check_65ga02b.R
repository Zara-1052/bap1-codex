# From research/R in mariner_env run   Rscript verification/rna/check_65ga02b.R
# Compare the archived fragment spot check, paired-only filter by library,
# and the two separate P90 flagstat accounts with the underlying GST records.
source("65_gst_runs/input_tables.R")
origin <- "../reviews/opus_audit"
lines <- readLines(file.path(origin,"gst_scale/logs/spotcheck_h5.log"))
record <- read_gst("chr19_positive_lengths.tsv")
depth <- read_gst("depth_by_chr.tsv")
earlier <- with(record,depth[depth$chrom == unique(chromosome) & depth$track == unique(track), ])
stopifnot(nrow(earlier) == 1L,nrow(record) == 8L)
fragment <- data.frame(field = c("positive_length","mapq30","archive_mapq30","unique_mapq30"),
                       observed = c(sum(record$fragments),sum(record$fragments[record$passes_mapq]),
                         sum(record$fragments[record$passes_mapq]),
                         sum(record$fragments[record$first_at_position & record$passes_mapq])),
                       expected = c(as.numeric(sub(".* all ","",lines[3L])),as.numeric(lines[2L]),
                           as.numeric(strsplit(lines[3L]," ")[[1]][4L]),earlier$frag_q30u))
print(fragment)

header <- read_gst("headers.tsv")
qc <- read_gst("bam_flags.tsv")
source <- readLines(file.path(origin,"gst_runs/verify/logs/v_g6_headers.log"))
receipt <- grep(" proper_pair_filter_PG_lines=",source,value = TRUE)
matched <- match(header$bam,sub(" .*","",receipt))
stopifnot(length(receipt) == 30L,!anyNA(matched),!anyDuplicated(matched))
published <- as.integer(sub(".*=","",receipt[matched]))
stopifnot(all(published == header$proper_pair_filter))
summary_text <- readLines(file.path(origin,"gst_young/verify/logs/pg_check.log"))
exception <- sub("_Bap1_.*","",header$bam[published == 0L])
stopifnot(grepl(paste(sum(published == 1L),"of",nrow(header)),summary_text,fixed = TRUE),
          length(exception) == 1L,grepl(exception,summary_text,fixed = TRUE))
# All sixteen flagstat lines are checkable in the two archived examples.
# Beyond standard flags there are no secondary or supplementary reads
# in these BAMs, so primary duplicates and mapped reads use the same totals.
flag_rows <- lapply(c(42L,44L),function(i) {
  starts <- match(paste("--- flagstat index_",i,sep = ""),source)
  rows <- source[starts+seq_len(16L)]
  x <- qc[startsWith(qc$bam,paste0("250724_index_",i,"_")), ]
  stopifnot(nrow(x) == 1L,x$records == x$primary,x$read1+x$read2 == x$records,
            all(grepl("^[0-9]+ [+] 0 ",rows)))
  values <- with(x,c(records,primary,secondary,supplementary,duplicates,duplicates,mapped,mapped,
                     read1+read2,read1,read2,proper,both,singletons,inter,inter_q5))
  data.frame(field = paste0("index",i,"_",sub("^[0-9]+ [+] 0 ","",rows)),
             observed = values,expected = as.numeric(sub(" .*","",rows)))
})
result <- rbind(fragment,data.frame(field = header$bam,observed = header$proper_pair_filter,
                                   expected = published),do.call(rbind,flag_rows))
readr::write_tsv(result,"verification/rna/65ga02b.tsv")
print(subset(result,observed != expected))
stopifnot(!anyNA(result),all(result$observed == result$expected),fragment$observed[1] == earlier$frag_all)
cat(nrow(result),"exact count checks. Recorded exception",exception,"\n")
