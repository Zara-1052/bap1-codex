# 59_masking/local_alignment.R
# Use the same trimmed mates on two indexes without changing any
# source, scratch receipt or trim. The 20b functions interpret SAM
# primary pairs, coordinates and mate quality explicitly in R.
source("20_fragments/mate_table.R")
source("shared/geo_records.R")
verify_trim <- function(folder,receipt,reports=TRUE) {
  names <- names(receipt$hashes)
  stopifnot(identical(basename(names),names),all(grepl("[.]trim[12][.]fq[.]gz$",names)))
  inputs <- file.path(folder,names)
  for (i in seq_along(inputs)) {
    if (!file.exists(inputs[i]) || nzchar(Sys.readlink(inputs[i]))) stop("Missing regular mate ",names[i])
    if (file_sha(inputs[i])!=receipt$hashes[[i]]) stop("Mate digest differs for ",names[i])
  }
  if (reports) for (report in c("fastp.json","fastp.html")) {
    path <- file.path(folder,report)
    if (!file.exists(path) || file.size(path)==0 || nzchar(Sys.readlink(path))) stop("Missing fastp report ",report)
  }
  invisible(inputs)
}
# The original staging pass linked the same trimmed files to two
# scratch paths. Use this helper only on isolated scratch copies.
stage_mates <- function(folder,destination,receipt,reports=TRUE) {
  files <- verify_trim(folder,receipt,reports)
  if (reports) files <- c(files,file.path(folder,c("fastp.json","fastp.html")))
  if (!dir.exists(destination)) dir.create(destination,recursive=TRUE)
  for (file in files) {
    target <- file.path(destination,basename(file))
    if (!file.exists(target) && !file.link(file,target)) stop("Cannot share ",file)
    stopifnot(identical(file_sha(file),file_sha(target)),!nzchar(Sys.readlink(target)))
  }
  verify_trim(destination,receipt,reports)
}
align_same_mates <- function(run,folder,destination,receipt,index,mm10,mariner,threads=4L) {
  verify_trim(folder,receipt)
  if (dir.exists(destination)) stop("Choose a fresh alignment directory for ",run)
  dir.create(destination,recursive=TRUE)
  bin <- file.path(mariner,"bin")
  decoder <- compile_bam_reader(mariner)
  nonempty <- function(f) {
    stream <- gzfile(f,"rb")
    on.exit(close(stream))
    length(readBin(stream,"raw",1L))>0L
  }
  results <- list()
  for (key in receipt$pairs) {
    mates <- file.path(folder,paste0(key,".trim",1:2,".fq.gz"))
    has <- vapply(mates,nonempty,TRUE)
    if (!all(has)) {
      if (any(has)) stop("Unmatched empty file in ",key)
      next
    }
    target <- file.path(destination,paste0(key,".bam"))
    options <- c("-p",threads,"--dovetail","--phred33","--seed","1","-x",index,
                 "-1",mates[1],"-2",mates[2])
    command <- paste(shQuote(file.path(bin,"bowtie2")),paste(shQuote(options),collapse=" "),
           "|",shQuote(file.path(bin,"samtools")),"view -b -o",shQuote(target),"-")
    cat(command,"\n")
    stopifnot(system2("bash",c("-o","pipefail","-c",shQuote(command)))==0L)
    results[[key]] <- read_fragment_pairs(target,"unsorted",file.path(bin,"samtools"),decoder,mm10)
  }
  pairs <- data.table::rbindlist(lapply(results,"[[","fragments"))
  totals <- colSums(do.call(rbind,lapply(results,"[[","counts")))
  stopifnot(totals["all_pairs"]==receipt$filtered_pairs,nrow(pairs)==totals["autosomes"],
            sum(pairs$mapq>=30)==totals["mapq30"])
  data.table::setorder(pairs,ch,left,span,mapq,fwd_r1)
  write_fragment_file(pairs,file.path(destination,paste0(run,".parquet")))
  write.table(as.data.frame(t(totals)),file.path(destination,"totals.tsv"),sep="\t",row.names=FALSE)
  totals
}
