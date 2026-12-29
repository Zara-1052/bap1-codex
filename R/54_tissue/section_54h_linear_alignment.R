# 54_tissue/section_54h_linear_alignment.R
# How sensitive are control placements to an independent linear alignment?
# Unit: two 151-base mates, directional Bismark alignment on lambda and pUC19.
# Inputs: both WT1 SRA candidate sets. Optionally supply the original four
# partial downloads in BAP1_GU_ENA. No network request is made here.
# Outputs: 54_tissue/bismark/<input>/<run>/ FASTQs, BAMs and reports.
# Working directory: research/R
# Rscript 54_tissue/section_54h_linear_alignment.R

source("shared/geo_records.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
prefixes <- Sys.getenv("BAP1_GU_ENA","")
software <- Sys.getenv("BAP1_BISMARK_BIN","/home/ubuntu/miniconda3/envs/emseq_env/bin")
reads <- file.path(work,"retained/sequence/em_ranges")
fasta <- file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
meta <- read.delim("54_tissue/tables/gu_prefix_first.tsv")
mode <- if (nzchar(prefixes)) "ena" else "candidate"
root <- file.path("54_tissue/bismark",mode)
dir.create(root,recursive=TRUE,showWarnings=FALSE)
root <- normalizePath(root)
index <- file.path(root,"linear")
dir.create(index,showWarnings=FALSE)

# 1. Isolate the two controls. The linear index cannot span the plasmid
# origin. Use the same aligner version and allow inserts up to 950 bases.
seq <- readLines(fasta)
titles <- grep("^>",seq)
name <- sub(" .*","",substring(seq[titles],2))
keep <- name %in% c("plasmid_puc19c","phage_lambda")
stopifnot(sum(keep)==2)
writeLines(seq[keep[findInterval(seq_along(seq),titles)]],file.path(index,"controls.fa"))
run_tool <- function(program,args,folder) {
  old <- setwd(folder)
  on.exit(setwd(old))
  path <- file.path(software,program)
  command <- paste(shQuote(path),paste(shQuote(args),collapse=" "))
  cat(command,"\n")
  status <- system2(path,shQuote(args),env=c(paste0("PATH=",software,":",Sys.getenv("PATH")),
                  paste0("HOME=",shQuote(folder)),paste0("TMPDIR=",shQuote(folder))))
  if (status!=0L) stop("Failed command ",command)
}
run_tool("bismark","--version",root)
run_tool("bowtie2","--version",root)
run_tool("bismark_genome_preparation",c("--bowtie2",index),root)

# 2. When an ENA prefix is present, read only the first two million
# complete pairs within that partial gzip. Verify the accession, sequence
# and quality length. Otherwise use the sparse candidate files intact.
ena_prefix <- function(path,run,out,n=2000000L) {
  source <- gzfile(path,"rt")
  sink <- file(out,"wt")
  on.exit({close(source); close(sink)})
  for (i in seq(1L,n,25000L)) {
    ids <- i:min(i+24999L,n)
    lines <- readLines(source,n=4L*length(ids))
    at <- seq(1L,length(lines),4L)
    names <- sub(" .*","",lines[at])
    stopifnot(identical(names,paste0("@",run,".",ids)),all(nchar(lines[at+1L])==151L),
              all(startsWith(lines[at+2L],"+")),all(nchar(lines[at+3L])==151L))
    lines[at] <- names
    writeLines(lines,sink)
  }
}
align_sample <- function(run) {
  folder <- file.path(root,run)
  dir.create(folder,showWarnings=FALSE)
  files <- file.path(folder,paste0(run,"_",1:2,".fq"))
  for (mate in 1:2) {
    if (mode=="ena") {
      path <- file.path(prefixes,paste0(run,"_",mate,".prefix"))
      stopifnot(file_sha(path)==meta$sha256[meta$run==run & meta$mate==mate])
      ena_prefix(path,run,files[mate])
    } else {
      path <- file.path(reads,paste0(run,"_prefix"),paste0("raw_",mate,".fq"))
      stopifnot(file.copy(path,files[mate],overwrite=TRUE),file_sha(path)==file_sha(files[mate]))
    }
  }
  run_tool("bismark",c("--genome_folder",index,"-X","950","--bam","--output_dir",folder,
                      "--temp_dir",folder,"-1",files[1],"-2",files[2]),folder)
  bam <- Sys.glob(file.path(folder,"*.bam"))
  stopifnot(length(bam)==1L)
  run_tool("samtools",c("quickcheck",bam),folder)
  data.frame(run,mode,mate=1:2,file=basename(files),bytes=file.size(files),sha256=vapply(files,file_sha,""))
}
inputs <- do.call(rbind,lapply(unique(meta$run),align_sample))
write_precise(inputs,file.path(root,"inputs.tsv"))
cat("Aligned",mode,"pairs. See",root,"\n")
