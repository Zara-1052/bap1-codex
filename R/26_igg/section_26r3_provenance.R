# 26_igg/section_26r3_provenance.R
# Are the surviving IgG alignment logs compatible with these tracks?
# Unit: a lab alignment report or one chromosome-wide signal total.
# Inputs: 26r coverage, historical Bowtie2 reports and the current
# lab configuration's read-length field only.
# Outputs: tables/identity/ candidate reports and approximate library
# sizes under both documented fragment-count conversions.
# Working directory: research/R
# Rscript 26_igg/section_26r3_provenance.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
directory <- file.path(Sys.getenv("BAP1_DATA_RS","/data/rs_256"),"workdir")
out <- "26_igg/tables/identity"
files <- list.files(file.path(directory,"logs"),pattern="IgG.*[.]bowtie2$",full.names=TRUE)
records <- fread(file.path(out,"characterize_summary.tsv"))
settings <- grep('"fastq_sequence_length"',readLines(file.path(directory,"current_config.json")),value=TRUE)
read_length <- as.integer(sub('^.*:[[:space:]]*([0-9]+).*$',"\\1",settings))
stopifnot(length(read_length)==1L,!is.na(read_length))

# 26r3.1  Separate merged logs from the original individual runs ----
# Do not add a merged experiment to the libraries used to produce it.
# Include the two later rabbit IgG reports as a provenance check only.
observed <- list()
for (path in files) {
  lines <- trimws(readLines(path))
  value <- function(pattern) {
    s <- grep(pattern,lines,value=TRUE)
    if(length(s)!=1L) stop("Check Bowtie2 log ",path," for ",pattern)
    as.numeric(sub(" .*","",s))
  }
  paired <- value(" reads; of these:")
  once <- value(" aligned concordantly exactly 1 time$")
  multiple <- value(" aligned concordantly >1 times$")
  rate <- as.numeric(sub("%.*","",grep("overall alignment rate",lines,value=TRUE)))
  observed[[path]] <- data.table(file=basename(path),modified=format(file.mtime(path),tz="UTC",usetz=TRUE),
      merged=startsWith(basename(path),"merged_"),CDH1=grepl("CDH1",path),pairs=paired,
      exactly_once=once,multiple,concordant=once+multiple,concordant_rate=(once+multiple)/paired,
      overall_percent=rate,configuration_length=read_length)
}
possible <- rbindlist(observed)
print(possible[,.(file,pairs,concordant,overall_percent)])

# 26r3.2  The approximate counts depend on how the track was made ----
# Both 150 and 300 value × bp per fragment are compatible with a
# three-bin footprint. The lower range is consistent with two mates
# contributing. These approximations cannot identify the experiment.
range <- records[,.(track,sum_autosomes,at_300=sum_autosomes/300,at_150=sum_autosomes/150,
           units_per_10kb_at_300=NA_real_,units_per_10kb_at_150=NA_real_)]
sizes <- fread(file.path(out,"contig_signal.tsv"))
area <- sizes[chrom %in% paste0("chr",1:19),.(autosomal_bp=sum(as.numeric(bp))),by=track]
range[area,on="track",c("units_per_10kb_at_300","units_per_10kb_at_150"):=
      list(at_300*10000/i.autosomal_bp,at_150*10000/i.autosomal_bp)]
print(range)
write_precise(possible,file.path(out,"alignment_candidates.tsv"))
write_precise(range,file.path(out,"count_sensitivity.tsv"))
cat("Saved the alignment and count evidence in",out,"\n")
