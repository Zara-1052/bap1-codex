# From research/R on EC2 in mariner_env run   Rscript verification/rna/check_65gs02b.R
# The job files no longer survive. Check the exact field positions given
# in the original study notes and match every observed log label.
source("65_gst_runs/input_tables.R")
audit <- "../reviews/opus_audit/gst_scale"
logs <- file.path(audit,"verify/logs")
record <- read.delim(file.path(audit,"results/lib_table.tsv"),quote = "",check.names = FALSE)
jobs <- read_gst("aligned_read_inputs.tsv",scale_tables)
tracks <- read_gst("gene_track_inputs.tsv",scale_tables)
field <- readLines(file.path(audit,"verify/README.md"))
stopifnot(any(grepl('$2=="adult"{print $1"\\t"$7}',field,fixed = TRUE)),
          any(grepl('NR>1{print $1"\\t"$7}',field,fixed = TRUE)),
          any(grepl('$10"\\t"$9',field,fixed = TRUE)))
adults <- record[record[[2L]] == "adult", ]
gene <- subset(jobs,measure == "gene_body")
window <- subset(jobs,measure == "window")
stopifnot(identical(gene$track,adults[[1L]]),identical(gene$bam,adults[[7L]]),
          identical(window$track,record[[1L]]),identical(window$bam,record[[7L]]))
historical <- grep("^start ",readLines(file.path(logs,"v_bedcov.log")),value = TRUE)
archive <- read.table(text = historical,header = FALSE)
stopifnot(nrow(archive) == nrow(gene),all(archive$V4[match(gene$track,archive$V3)] == gene$bam))
rows <- grep(" windows=",readLines(file.path(logs,"v_wincov.log")),value = TRUE)
logged <- read.table(text = rows)
stopifnot(nrow(logged) == nrow(window),setequal(logged$V2,window$track))
label <- c(as.vector(rbind(paste0(adults[[1L]],"__rnorm"),paste0(adults[[1L]],"__norm"))),
           "pooled_ctrl","pooled_mut")
input <- c(as.vector(rbind(adults[[10L]],adults[[9L]])),file.path(repositories,"sdsc/bigwigs",c("MeCP2Ctrl.bw","MeCP2Mut.bw")))
stopifnot(identical(tracks$label,label),identical(tracks$input,input),
          identical(tracks$ratio_input,c(as.vector(rbind(adults[[9L]],NA_character_)),NA_character_,NA_character_)))
rows <- grep(" aut_total ",readLines(file.path(logs,"v_bigwig.log")),value = TRUE)
hits <- read.table(text = rows,colClasses = "character")
stopifnot(nrow(hits) == length(label),setequal(hits$V1,label),
          identical(tracks$label[!is.na(tracks$ratio_input)],hits$V1[match(tracks$label[!is.na(tracks$ratio_input)],hits$V1)]))
stopifnot(all(is.na(tracks$ratio_input) == (hits$V5[match(label,hits$V1)] == "nan")))
aliases <- tracks$input != tracks$measurement_path
digest <- function(paths) unname(tools::md5sum(paths))
copies <- data.frame(label = tracks$label[aliases],original = digest(tracks$input[aliases]),
                     used = digest(tracks$measurement_path[aliases]))
print(copies)
stopifnot(nrow(copies) == 2L,all(copies$original == copies$used),!anyNA(copies))
readr::write_tsv(copies,"verification/rna/65gs02b_pooled.tsv")

# Verify each element of the four-column BED projections. Ties in start
# would require checking the sort utility's full-line fallback.
folder <- file.path(scale_tables,"bed")
four <- function(name) read.delim(file.path(folder,name),header = FALSE,quote = "")
genes <- four("genes.bed")
small <- four("genes4.bed")
win <- four("win_all_id.sorted.bed")
window_input <- read_gst("scale_windows.rds",scale_tables)
d <- subset(window_input,chrom %in% autosomes)
reference <- d[order(d$chrom,d$a,method = "radix"),c("chrom","a","b","row_id")]
stopifnot(identical(small,genes[1:4]),!anyDuplicated(reference[c("chrom","a")]),
          all(as.matrix(win) == as.matrix(reference)),all(logged$V3 == paste0("windows=",nrow(win))))
counts <- data.frame(role = c("adult BAM","all BAM","BigWig","gene BED","window BED"),
                     checked = c(nrow(gene),nrow(window),nrow(tracks),nrow(small),nrow(win)))
print(counts)
readr::write_tsv(counts,"verification/rna/65gs02b.tsv")
