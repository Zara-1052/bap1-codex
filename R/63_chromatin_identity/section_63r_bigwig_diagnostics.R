# 63_chromatin_identity/section_63r_bigwig_diagnostics.R
# Do bin widths and intensity steps support inferring counts from normalized BigWigs?
# Unit    One track, its runs across Bap1, and base-integrated signal in the core and flanks.
# Inputs  63a laboratory BigWig paths. No BAM calibration enters this check.
# Outputs 63_chromatin_identity/tables/{bin_probe,bin_examples,k36_direct}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63r_bigwig_diagnostics.R

source("shared/precision.R")
source("shared/formats.R")
source("63_chromatin_identity/track_counts.R")
out <- "63_chromatin_identity/tables"
tracks <- subset(read.delim(file.path(out,"libraries.tsv")),source=="bigwig")
data.table::setDTthreads(1L)

# 1. Inspect the observed runs, including partially covered boundary
# bins. Retain each track's first six records and distinct positive levels.
inspect_track <- function(path) {
  bw <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(bw$close())
  # Some header integers exceed 2^31. Convert them to text in the
  # decoder, before the default Python-to-R integer conversion.
  fields <- c("version","nLevels","nBasesCovered","minVal","maxVal","sumData","sumSquared")
  values <- bw$header()
  header <- as.data.frame(as.list(setNames(vapply(fields,function(key)
    reticulate::py_str(values[[key]]),""),fields)))
  v <- read_runs(bw,"chr14",31243400L,31267400L)
  widths <- v[,2]-v[,1]
  levels <- sort(unique(round(v[v[,3]>0,3],6)))
  first <- data.frame(file=basename(path),start=head(v[,1]),end=head(v[,2]),value=head(v[,3]))
  # 2. Estimate a track-specific unit on a wider sample. This pilot
  # diagnostic used absolute error from an integer. The final 63b
  # screen normalized that error by the size of the multiple.
  sample <- read_runs(bw,"chr14",30000000L,33000000L)
  positive <- sample[sample[,3]>0,3]
  unit <- min(positive)
  multiples <- positive/unit
  core <- track_integral(bw,"chr14",31254032L,31256791L,unit)
  left <- track_integral(bw,"chr14",31243400L,31253400L,unit)
  right <- track_integral(bw,"chr14",31257400L,31267400L,unit)
  distal <- track_integral(bw,"chr14",31243400L,31249000L,unit)
  diagnostic <- data.frame(file=basename(path),n_intervals=nrow(v),header,
     min_width=min(widths),median_width=median(widths),max_width=max(widths),distinct=length(levels),
     levels=paste(sprintf("%.6f",head(levels,8L)),collapse=","),unit=unit,absolute_deviation=max(abs(multiples-round(multiples))),
     core=core,flank=left+right,ratio=core/(left+right),
     core_signal=core*unit*50,flankB_signal=(distal+right)*unit*50)
  list(diagnostic=diagnostic,first=first)
}
# The original pilot argv lists were not stored. Apply the same two
# probes to every available primary or calibration track.
measured <- lapply(tracks$path,inspect_track)
probe <- cbind(tracks[c("library","mark","role")],do.call(rbind,lapply(measured,"[[","diagnostic")))
examples <- do.call(rbind,lapply(measured,"[[","first"))
print(head(probe[c("library","n_intervals","unit","absolute_deviation","core","flank","ratio")]))
write_precise(probe,file.path(out,"bin_probe.tsv"))
write_precise(examples,file.path(out,"bin_examples.tsv"))

# 3. H3K36me3 has no corresponding BAM. Independently compare
# integrated signal with the pooled other controls of this mark.
k36 <- subset(probe,mark=="H3K36me3")
k36$index <- as.integer(sub("^.*_index_([0-9]+)_.*","\\1",k36$file))
k36$label <- sub("^.*Math1_([^_]+)_H3K36.*","\\1",k36$file)
control <- startsWith(k36$label,"ctrl")
k36$core_flankB <- k36$core_signal/k36$flankB_signal
k36$reference <- vapply(seq_len(nrow(k36)),function(i) {
  ok <- control & seq_len(nrow(k36))!=i
  sum(k36$core_signal[ok])/sum(k36$flankB_signal[ok])
},0)
k36$retention <- k36$core_flankB/k36$reference
direct <- k36[order(k36$index),c("library","index","label","core_signal","flankB_signal",
                              "core_flankB","reference","retention")]
print(direct)
write_precise(direct,file.path(out,"k36_direct.tsv"))
cat(nrow(probe),"track diagnostics saved in",out,"\n")
