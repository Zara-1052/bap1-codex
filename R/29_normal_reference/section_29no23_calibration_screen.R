# 29_normal_reference/section_29no23_calibration_screen.R
# Are the control oligonucleotides detectable in these particular libraries?
# Unit    one mate sequence in the first 100,000 spots of a selected library
# Inputs  lab standard reference, printed prefix totals, optional local verified FASTQ pairs
# Outputs sequence and strand assignments, historical support and any newly measured prefix hits
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no23_calibration_screen.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_normal_reference/tables/alignment"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- fread("29_coding/tables/parmar_libraries.tsv",integer64="double")
study <- "../investigations/polycomb"
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/parmar")
source("29_normal_reference/prefix_barcodes.R")
template <- Sys.getenv("KMETSTAT_TEMPLATE","/media/rs_256/k_metstat_script.sh")
raw <- Sys.getenv("BAP1_BARCODE_FASTQS")
n <- 100000L
logs <- c(SRR37101544="kmetstat_adult",SRR30339659="parmar_pilot",SRR30339661="parmar_step_35",
           SRR30339658="parmar_step_63",SRR30339660="parmar_step_86")

# 29no23.1  Validate both orientations before reading any molecules ----
# This sequence check tests the matching rule alone. It supplies
# no information about the experimental frequency of a standard.
reference <- standard_barcodes(template)
stamp <- digest::digest(file=template,algo="sha256")
print(reference[,.(tags=.N),by=.(mark,direction)])
control <- paste0("T",reference$sequence,"C")
stopifnot(all(barcode_hits(control,reference)==1L),
          barcode_hits(rep(paste0(control[1],control[1]),2),reference)[1L]==2L)
write_precise(reference,file.path(out,"barcode_reference.tsv"))

# 29no23.2  Recover totals from the retained run logs ----
# A recorded total of zero implies zero for each nonnegative cell.
# The removed FASTQs prevent an independent biological recount.
history <- recount <- list()
for (id in names(logs)) {
  lines <- readLines(file.path(study,"logs",paste0(logs[[id]],".log")),warn=FALSE)
  calls <- grep(paste0("^",id," [12] .* barcode occurrences "),lines,value=TRUE)
  rows <- strsplit(calls," ",fixed=TRUE)
  stopifnot(length(rows)==2L)
  for (mate in 1:2) {
    recorded <- rows[[mate]]
    total <- as.integer(tail(recorded,1))
    stopifnot(as.integer(recorded[2])==mate,as.integer(recorded[4])==n,total==0)
    key <- paste(id,mate)
    history[[key]] <- data.table(accession=id,mate=mate,n=n,
       mark=reference$mark,tag=reference$tag,direction=reference$direction,hits=0L,template_sha=stamp)
    path <- file.path(raw,id,recorded[3L])
    if (nzchar(raw) && file.exists(path)) {
      hits <- barcode_prefix(path,reference,n)
      recount[[key]] <- cbind(accession=id,mate=mate,n=n,reference,hits=hits)
    }
  }
}
reported <- rbindlist(history)
print(reported[,.(cells=.N,total=sum(hits)),by=.(accession,mate)])
write_precise(reported,file.path(out,"reported_prefixes.tsv"))
if (length(recount)) {
  write_precise(rbindlist(recount),file.path(out,"new_prefixes.tsv"))
} else cat("No matching raw prefix staged. No new experimental hit counts.\n")
cat("Saved barcode definitions and recorded evidence in",out,"\n")
