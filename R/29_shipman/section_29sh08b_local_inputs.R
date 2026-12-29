# 29_shipman/section_29sh08b_local_inputs.R
# How can the earliest aligned fragment be regenerated when the original read archives are available?
# Unit    one normalized SRA or ENA run, optional local read pair and alignment block
# Inputs  29sh06–08 keys, spot draw, original source or mate files if locally staged, Bowtie2 and the field decoder
# Outputs archive availability and optional regenerated fragment records kept outside the retained-input analysis
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh08b_local_inputs.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
library(jsonlite)
manifest <- fread(file.path(out,"read_sources.tsv"),integer64="double")
target <- 1500000L
source("29_shipman/staged_reads.R")
draws <- fread(file.path(out,"spot_draws.tsv"))
parts <- fread(file.path(out,"depletion_subset_original_ranges.tsv"),integer64="double")
plan <- fread(file.path(out,"depletion_subset_alignment_checks.tsv"))
mappings <- fread(file.path(out,"mappings.tsv"))
from <- Sys.getenv("BAP1_SHIPMAN_READS")
destination <- Sys.getenv("BAP1_SHIPMAN_ALIGN")
requested <- Sys.getenv("BAP1_PUBLIC_ACCESSION","SRR26115384")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
bin <- file.path(work,"environments/mariner_env/bin")
indexes <- c(hard=Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),
             full=file.path(work,"reference_data/mm10_full/mm10"))

# 29sh08b.1  Check identity before reading an individual base ----
# The first sample has both ENA mate digests from its successful
# transfer. The other samples use their normalized SRA sources.
# Staged files should carry their accession, for example SRR26115384.sra.
sources <- manifest[,.(accession,filename=paste0(accession,".sra"),route="SRA",bytes=nbytes,md5)]
ena <- fread(file.path(out,"ena_hashes.tsv"))
ena[,accession:=sub("_.*","",filename)]
ena[,route:="ENA"]
available <- rbind(sources,ena,use.names=TRUE)
available[,path:=file.path(from,filename)]
available[,present:=nzchar(from) & file.exists(path)]
if (any(available$present)) {
  present <- available[present==TRUE]
  correct <- file.size(present$path)==present$bytes & unname(tools::md5sum(present$path))==present$md5
  if (!all(correct)) {
    print(present[!correct])
    stop("Unrecognized staged file")
  }
}
print(available[,.(accession,filename,present)])
write_precise(available[,!"path"],file.path(out,"read_availability.tsv"))

# 29sh08b.2  Select the actual read pairs and preserve their qualities ----
# SRA FASTQ1 writes two consecutive records. The archive reader
# converts each paired spot to two output FASTQs for the aligner.
here <- available[accession==requested & present==TRUE]
if (!nrow(here)) {
  cat("No raw reads staged. Retained pair analysis starts at 29sh08.\n")
} else {
  stopifnot(nzchar(destination),nrow(manifest[accession==requested])==1L)
  folder <- file.path(destination,requested)
  if (dir.exists(folder)) stop("Choose a fresh output directory")
  dir.create(folder,recursive=TRUE)
  decoder <- compile_bam_reader(dirname(bin),folder)
  chosen <- readRDS(file.path(out,"draws",paste0(requested,".rds")))
  sample <- manifest[accession==requested]
  spots <- logical(sample$reads)
  spots[chosen] <- TRUE
  receipt <- draws[accession==requested]
  extractions <- list()
  for (route_name in unique(here$route)) {
    root <- file.path(folder,route_name)
    dir.create(root)
    paths <- here[route==route_name][order(filename),path]
    if (route_name=="ENA") {
      stopifnot(length(paths)==2L)
      decoded <- decode_ena(paths,spots,sample$reads,root)
    } else {
      pieces <- parts[accession==requested]
      decoded <- if (nrow(pieces)) decode_parts(paths,spots,pieces,requested,root) else
          decode_staged_pairs(paths,1L,sample$reads,root,keep=spots,read_name=requested)
    }
    stopifnot(decoded$pairs==target,decoded$bases==sample$bases,
       identical(fingerprint(decoded$paths),c(receipt$sha_mate1,receipt$sha_mate2)))
    extractions[[route_name]] <- decoded$paths
  }

  # 29sh08b.3  Align the same ordered templates on each recorded index ----
  # The second reference originally ran only for IP1, input1 and
  # input2. Keep any new full-index extensions separate from that set.
  for (version in names(indexes)) {
    request <- plan[accession==requested]
    if (version=="hard") request <- data.table(offset=0L,all_pairs=target)
    if (!nrow(request)) request <- data.table(offset=seq(0L,target-1L,by=125000L),all_pairs=125000L)
    recovered <- align_spots(extractions[[1L]],request,indexes[[version]],bin,decoder)
    original <- mappings[accession==requested & reference==version]
    if (nrow(original)) {
      stamp <- digest::digest(encode_templates(recovered$fragments),algo="sha256",serialize=FALSE)
      stopifnot(stamp==original$sha)
    }
    saveRDS(recovered,file.path(folder,paste0(version,".rds")))
    print(recovered$metrics)
  }
  cat("Saved newly aligned fragments in",folder,"\n")
}
