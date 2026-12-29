# 59_cerebellar_dnmt/alignment_inputs.R
# Inputs to the independent raw read filter diagnostic. Preserve the
# distinction between one logged example, a full run, and a fixture.
source("59_cerebellar_dnmt/cerebellar_profiles.R")
dnmt_raw <- "59_cerebellar_dnmt/raw"
study_archive <- "../investigations/cerebellar_dnmt"
raw_directory <- Sys.getenv("BAP1_GABEL_READS",file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),
                      "scratch/cerebellar_dnmt"))
mm10_complete <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10_full/mm10.fa")
# Four-line FASTQ. The first whitespace-delimited field identifies
# the pair. Retain quality strings on their original orientation here.
parse_mate <- function(lines) {
  stopifnot(length(lines)%%4L==0L)
  i <- which(seq_along(lines)%%4L==1L)
  stopifnot(all(startsWith(lines[i],"@")),all(startsWith(lines[i+2L],"+")),
            all(nchar(lines[i+1L])==nchar(lines[i+3L])))
  data.frame(id=sub(" .*","",lines[i]),seq=lines[i+1L],quality=lines[i+3L],stringsAsFactors=FALSE)
}
pair_reads <- function(first,second,run,offset=0L) {
  stopifnot(identical(first$id,second$id))
  data.frame(run,fragment=offset+seq_len(nrow(first)),id=first$id,r1=first$seq,q1=first$quality,
              r2=second$seq,q2=second$quality,stringsAsFactors=FALSE)
}
