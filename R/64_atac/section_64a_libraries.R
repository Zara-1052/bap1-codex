# 64_atac/section_64a_libraries.R
# Which adult ATAC measurements can be linked to the laboratory sample sheet?
# Unit    One biological library, across the historical and surviving alignment paths.
# Inputs  ATAC_instance.csv, 20a library map, 251126 BAMs and fragment Parquets.
# Outputs 64_atac/tables/{libraries,idxstats_mapped,input_paths}.tsv.
# From research/R in mariner_env run   Rscript 64_atac/section_64a_libraries.R

source("shared/precision.R")
out <- "64_atac/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
lab <- Sys.getenv("LAB_2","/data2/rs_256")
sheet <- file.path(lab,"workdir/DPA/samplesheets/ATAC_instance.csv")
raw <- file.path(lab,"hic/cool/mariner_hi-c/peaks/atac_seq/raw")
registry <- read.delim("20_fragments/tables/local_bams.tsv")
order <- c(paste0("ATACctrl",1:6),paste0("ATACmut",1:6))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)

# 1. Order controls before mutants. Replicates 1–3 and 4–6 map
# to separate collection dates in the public record. Check the
# YYMMDD labels independently against each historical filename.
lab_sheet <- read.csv(sheet,fileEncoding="UTF-8-BOM")
lab_sheet$sample <- paste0("ATAC",lab_sheet$SampleID)
current <- subset(registry,assay=="ATAC" & stage=="adult" & role=="primary")
stopifnot(setequal(lab_sheet$sample,order),setequal(current$sample,order),
          !anyDuplicated(lab_sheet$sample),!anyDuplicated(current$sample))
x <- lab_sheet[match(order,lab_sheet$sample),]
m <- current[match(order,current$sample),]
date <- format(as.Date(m$collection),"%y%m%d")
recorded <- sub("^.*(250310|250731).*","\\1",basename(x$bamReads))
stopifnot(identical(x$Condition,m$gt),identical(date,recorded),all(x$Replicate==rep(1:6,2)))
sorted <- file.path(dirname(m$bam),paste0("sorted_",basename(m$bam)))
fragments <- file.path(work,"retained/fragments/original",paste0(order,".parquet"))
samples <- data.frame(library=order,genotype=m$gt,date,replicate=x$Replicate,
  accession=m$run,sex=m$sex,age=m$age,paired_bam=m$bam,bam=sorted,fragments)
files <- data.frame(library=order,original_bam=x$bamReads,original_exists=file.exists(x$bamReads),
  peak=x$Peaks,at_sheet_path=file.exists(x$Peaks),raw_copy=file.path(raw,basename(x$Peaks)))
files$at_copy <- file.exists(files$raw_copy)
print(files[c("library","original_exists","at_sheet_path","at_copy")])
write_precise(files,file.path(out,"input_paths.tsv"))
available <- file.exists(m$bam) & file.exists(sorted) & file.exists(fragments)
if (!all(available)) {
  print(samples[!available,])
  stop("Missing realignment or paired-fragment input")
}
write_precise(samples,file.path(out,"libraries.tsv"))

# 2. Count mapped alignments on every contig from the sorted index.
# Keep chrM and both mates. This denominator differs from the proper
# fragment total, and it does not impose the later MAPQ floor.
sizes <- do.call(rbind,lapply(seq_len(nrow(samples)),function(i) {
  d <- Rsamtools::idxstatsBam(samples$bam[i])
  data.frame(library=samples$library[i],mapped=sum(d$mapped),
    chrM_mapped=sum(d$mapped[d$seqnames=="chrM"]),bam=samples$bam[i])
}))
print(sizes[1:3])
write_precise(sizes,file.path(out,"idxstats_mapped.tsv"))
cat("The 251126 files are later realignments. Original inputs present at",
    sum(files$original_exists),"sample-sheet paths. Results saved in",out,"\n")
