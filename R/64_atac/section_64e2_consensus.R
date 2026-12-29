# 64_atac/section_64e2_consensus.R
# Which replicate and interval rules produced the full-peak consensus?
# Unit    A continuous interval of shared peak coverage across files of each genotype.
# Inputs  64a file map, 64b reported tests, 64e peaks, laboratory consensus BEDs and blacklist.
# Outputs 64_atac/consensus/{reported_keys,source_files,omitted,merged_intervals}.tsv.gz
#         plus agreement.tsv and chromosome_summary.tsv.
# From research/R in mariner_env run   Rscript 64_atac/section_64e2_consensus.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
inputs <- "64_atac/tables"
out <- "64_atac/consensus"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
archive <- file.path(lab,"hic/cool/mariner_hi-c/peaks/atac_seq")
mask <- file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed")
full <- readRDS(file.path(inputs,"reports.rds"))$full
files <- read.delim(file.path(inputs,"input_paths.tsv"))
standard <- paste0("chr",c(1:19,"X","Y"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)

# 1. The verifier located the input directory after a search by
# reported row count had failed. Use the actual 10 files there.
# Their names identify which biological samples were omitted.
sources <- subset(files,at_copy)
ids <- sub("^ATAC","",sources$library)
print(ids)
stopifnot(setequal(sources$raw_copy,list.files(file.path(archive,"raw"),pattern="[.]bed$",full.names=TRUE)))
write_precise(files,file.path(out,"source_files.tsv.gz"))
sets <- lapply(sources$raw_copy,function(path)
  subset(read_bed(path),chr %in% standard))
names(sets) <- ids
control <- shared_bases(sets[startsWith(ids,"ctrl")],minimum=2L)
mutant <- shared_bases(sets[startsWith(ids,"mut")],minimum=2L)
joint <- union_extent(rbind(control,mutant))
cat(nrow(control),"control and",nrow(mutant),"mutant intervals produce",nrow(joint),"regions\n")
write_precise(joint,file.path(out,"merged_intervals.tsv.gz"))

# 2. Test coordinate conventions against each proposed file before
# inferring which one supplied the regions. A half-open BED start
# s corresponds to the one-based closed coordinate s+1.
tables <- c("consensus_all","consensus_all_combined","consensus_all_500bp",
            "consensus_control_all","consensus_mutant_all")
versions <- setNames(lapply(file.path(archive,paste0(tables,".bed")),read_bed),tables)
collected <- list()
for (shift in c(1L,0L)) {
  candidate <- with(full,data.frame(chr=Peak_Chr,start=Peak_Start-shift,end=Peak_End))
  k <- bed_key(candidate)
  for (name in tables) {
    x <- versions[[name]]
    collected[[paste(name,shift)]] <- data.frame(file=name,subtracted=shift,rows=nrow(x),
      identical=length(intersect(k,bed_key(x))),tested=length(k))
  }
}
agreement <- do.call(rbind,collected)
print(agreement)
write_precise(agreement,file.path(out,"agreement.tsv"))

# 3. Keep the complete consensus and all omitted intervals.
# The 75,867 tested rows are a strict subset of the laboratory file.
# Relate the reported width to the actual BED width for every row.
listed <- versions$consensus_all_combined
stopifnot(!anyDuplicated(bed_key(joint)),!anyDuplicated(bed_key(listed)),
          setequal(bed_key(joint),bed_key(listed)))
candidate <- with(full,data.frame(chr=Peak_Chr,start=Peak_Start,end=Peak_End))
j <- match(bed_key(candidate),bed_key(listed))
if (anyNA(j)) {
  print(head(full[is.na(j),]))
  stop("Full-width row absent from the proposed source list")
}
keys <- data.frame(rid=full$rid,source_row=j,listed[j,],bed_width=listed$end[j]-listed$start[j],
                   reported_width=full$width,q=full$FDR,fold=full$Fold)
stopifnot(all(keys$reported_width==keys$bed_width+1L))
write_precise(keys,file.path(out,"reported_keys.tsv.gz"))
omitted <- listed[!seq_len(nrow(listed)) %in% j,]
omitted$width <- omitted$end-omitted$start
omitted$blacklisted <- GenomicRanges::countOverlaps(bed_ranges(omitted),bed_ranges(read_bed(mask)))>0L
by_chr <- as.data.frame(table(omitted$chr),stringsAsFactors=FALSE)
names(by_chr) <- c("chr","dropped")
print(by_chr[order(-by_chr$dropped),])
print(summary(omitted$width))
print(table(omitted$blacklisted))
write_precise(omitted,file.path(out,"omitted.tsv.gz"))
write_precise(by_chr,file.path(out,"chromosome_summary.tsv"))
cat("Saved the reported and dropped regions to",out,"\n")
