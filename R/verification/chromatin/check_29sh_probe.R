source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_shipman/tables"
archive <- file.path(retained,"assay_controls")

# The six example reads in the original archive probe are genuine and
# predate the first selected spot. This is an isolated parser and
# aligner check. It supplies no replacement for the missing selected reads.
source("29_shipman/staged_reads.R")
source("29_reference/chip_sources.R")
source("29_shipman/deposited_signal.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
mars <- file.path(work,"environments/mariner_env")
scratch <- tempfile("probe_",tmpdir=Sys.getenv("TMPDIR"))
dir.create(scratch)
decoder <- compile_bam_reader(mars,scratch)
probe <- readLines("../investigations/polycomb/logs/archive_probe.log",warn=FALSE)
headers <- grep("^@SRR26115384[.]sra[.][1-3][.][12] ",probe)
stopifnot(length(headers)==6L)
# Use the original mate lines and the recorded header transformation.
# Only the compressed ENA-like packaging is generated for this test.
paths <- character()
for (mate in 1:2) {
  pos <- headers[seq(mate,6,by=2)]
  id <- paste0("@SRR26115384.",1:3,"/",mate)
  items <- as.vector(rbind(id,probe[pos+1L],"+",probe[pos+3L]))
  path <- file.path(scratch,paste0("mate",mate,".fastq.gz"))
  stream <- gzfile(path,"wt")
  writeLines(items,stream)
  close(stream)
  paths <- c(paths,path)
}
decoded <- decode_ena(paths,rep(TRUE,3L),3L,scratch)
stopifnot(decoded$pairs==3L,decoded$bases==606L)
indices <- c(hard="/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10",
             full=file.path(work,"reference_data/mm10_full/mm10"))
outcome <- list()
for (name in names(indices)) {
  index <- indices[[name]]
  result <- map_fragment_range(decoded$paths,0L,3L,index,1L,file.path(mars,"bin"),decoder)
  sam <- file.path(scratch,paste0(name,".sam"))
  packed <- file.path(scratch,paste0(name,".bin"))
  args <- c("-p","1","--dovetail","--phred33","--seed","1","-x",index,
            "-1",decoded$paths[1],"-2",decoded$paths[2],"-S",sam)
  stopifnot(system2(file.path(mars,"bin/bowtie2"),args)==0L)
  actual <- system2(file.path(work,"retained/fragments/pairs"),c(sam,packed),stdout=TRUE)
  statistics <- as.numeric(strsplit(actual,"\t")[[1L]])
  names(statistics) <- c("all_pairs","proper","autosomes","mapq30","sex_x","sex_y","disagree_tlen")
  print(rbind(recount=result$totals,compiled=statistics[names(result$totals)]))
  bytes <- readBin(packed,"raw",n=file.size(packed))
  stopifnot(identical(encode_templates(result$fragments),bytes),all(result$totals==statistics[names(result$totals)]))
  outcome[[name]] <- as.data.table(as.list(result$totals))
}
data <- rbindlist(outcome,idcol="reference")
print(data)
write_precise(data,"verification/chromatin/fields/29sh_probe_pairs.tsv")
# Validate 10 kb integration separately on a retained real BigWig
# from 29f. Never use this other sample in the depletion analysis.
source <- fread("29_reference/tables/laas_original_files.tsv")[1L]
path <- source$path
stopifnot(file.exists(path),fingerprint(path)==source$sha256)
chr <- "chr1"
bins <- read_chromosome(path,chr,bp[[chr]])
handle <- reticulate::import("pyBigWig",convert=TRUE)$open(path)
locations <- unique(round(seq(1L,length(bins),length.out=200)))
expected <- vapply(locations,function(j)
       handle$stats(chr,as.integer((j-1)*10000),as.integer(j*10000),type="mean",exact=TRUE)[[1L]],0)
handle$close()
# Same single-precision output tolerance as the original direct check.
error <- abs(bins[locations]-expected)
stopifnot(all(error<=1e-7+1e-6*abs(expected)))
write_precise(data.table(gsm=source$gsm,chrom=chr,window0=locations-1L,estimated=bins[locations],
             direct=expected,difference=error),"verification/chromatin/fields/29sh_probe_signal.tsv")
cat("Reader test only",source$gsm,length(locations),"actual deposited bins. Maximum error",max(error),"\n")
