# 26_background/section_26g_sequence.R
# Are the regional H2AK119ub changes explained by GC content or masking?
# Unit: a 1 Mb autosomal interval with at least 200 kb of quiet bins.
# Inputs: 26c mean maps, unmasked mm10 FASTA and 22a lab-readable fractions.
# Outputs: tables/maps/map_gc.tsv, double-precision sensitivity and models.
# Working directory: research/R
# Rscript 26_background/section_26g_sequence.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fasta <- file.path(work,"reference_data/mm10.fa")
index <- fread(paste0(fasta,".fai"),header=FALSE,integer64="double",
               col.names=c("chrom","size","offset","bases","line_width"))
out <- "26_background/tables/maps"
map <- fread(file.path(out,"regional_maps_1mb_mean.tsv.gz"))
np <- reticulate::import("numpy",convert=FALSE)

# 26g.1  Preserve lower case in the source sequence ----
# The FASTA index counts line endings in byte offsets. Read one window
# at a time to avoid uppercasing any bases in the file decoder.
extract_windows <- function(chr) {
  row <- index[chrom==chr]
  size <- row$size
  sequence <- file(fasta,"rb")
  on.exit(close(sequence))
  rf <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$rf
  parts <- list()
  for (window in 0:(size%/%1000000)) {
    start <- window*1000000
    end <- min(size,start+1000000)
    offset <- row$offset+(start%/%row$bases)*row$line_width+start%%row$bases
    seek(sequence,where=offset,origin="start")
    bytes <- readBin(sequence,"raw",n=ceiling((end-start)/row$bases)*row$line_width+2L)
    code <- as.integer(bytes[bytes!=as.raw(10L) & bytes!=as.raw(13L)])[seq_len(end-start)]
    stopifnot(!anyNA(code))
    gc <- sum(code %in% c(67L,71L,99L,103L))
    at <- sum(code %in% c(65L,84L,97L,116L))
    # The archived readability mean excludes a terminal partial bin
    # and used a float32 reduction. Repeat that storage convention in
    # addition to a direct double-precision mean on the same bin set.
    values <- rf[(start%/%50+1L):(end%/%50)]
    total32 <- as.numeric(reticulate::py_to_r(np$sum(np$asarray(values,dtype="float32"))))
    parts[[window+1L]] <- data.table(chrom=chr,mb=window,gc=gc/max(gc+at,1L),
      lab_readable=float32(total32/length(values)),lower_frac=mean(code>=97L),
      readable_double=mean(values),valid_bp=gc+at,lower_bp=sum(code>=97L))
  }
  rbindlist(parts)
}
tables <- list()
for (chr in paste0("chr",1:19)) {
  tables[[chr]] <- extract_windows(chr)
  cat(format(Sys.time()),chr,nrow(tables[[chr]]),"windows\n")
}
genome <- rbindlist(tables)
write_precise(genome,file.path(out,"genomic_sequence.tsv"))
joined <- merge(genome,map[,.(chrom,mb,ub_map=H2AK119ubLate,me1_map=H3K27me1Late)],by=c("chrom","mb"))
stopifnot(nrow(joined)==nrow(map),!anyDuplicated(joined,by=c("chrom","mb")))
write_precise(joined[,!c("readable_double","valid_bp","lower_bp")],file.path(out,"map_gc.tsv"))

# 26g.2  Report the unidentifiable lower-case effect explicitly ----
# With all letters uppercase this term is constant. Excluding the term
# leaves the fitted variation unchanged. Its correlation is undefined.
form <- lm(ub_map~gc+lab_readable+lower_frac,joined)
reduced <- lm(ub_map~gc+lab_readable,joined)
double <- lm(ub_map~gc+readable_double,joined)
print(coef(form))
print(joined[,lapply(.SD,function(x) if(uniqueN(x)>1L) cor(x,ub_map,method="spearman") else NA_real_),
             .SDcols=c("gc","lab_readable","lower_frac","me1_map")])
quality <- data.table(model=c("original","no_constant_column","double"),
       rank=c(form$rank,reduced$rank,double$rank),
       R2=c(summary(form)$r.squared,summary(reduced)$r.squared,summary(double)$r.squared))
print(quality)
write_precise(quality,file.path(out,"map_gc_models.tsv"))
cat("Saved sequence and masking measurements in",out,"\n")
