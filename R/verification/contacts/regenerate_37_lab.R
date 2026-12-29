# Rscript verification/contacts/regenerate_37_lab.R from research/R
# Repeat the reference conversion and network calculation for one map
# in a private R tempdir. Run once per BAP1_25_SAMPLE in the source table.
# Each process reads a 5 kb source and writes a single 25 kb candidate.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
project <- "37_nuclear/tables"
contact_reference <- "../investigations/nuclear/results"
sample_id <- Sys.getenv("BAP1_25_SAMPLE")
scratch <- normalizePath(Sys.getenv("TMPDIR"),mustWork=TRUE)
private <- Sys.getenv("BAP1_NETWORK_REFERENCE",file.path(scratch,"network_reference"))
python <- Sys.getenv("RETICULATE_PYTHON","/data2/codex/work/environments/astra/bin/python")
hictk <- file.path(Sys.getenv("HICTK_PREFIX","/home/ubuntu/miniconda3/envs/hictk"),"bin/hictk")
script <- "verification/contacts/regenerate_37_reference.py"
grid <- readRDS(file.path(project,"lab25_grid.rds"))
records <- fread(file.path(contact_reference,"lab25.tsv"))
records[,id:=paste(age,sample,sep="_")]
trial <- records[id==sample_id]
if(nrow(trial)!=1L) {
  print(records[,.(age,sample,id)])
  stop("Specify BAP1_25_SAMPLE from the id column")
}
stopifnot(startsWith(normalizePath(tempdir()),paste0(scratch,"/")),
          !file.exists(file.path(private,"lab25",paste0(sample_id,".json"))),
          sample_id %in% colnames(grid$chosen),
          all(grid$chosen[,sample_id]==grid$common))
cat("Checking",sample_id,"in",tempdir(),"\n")
print(trial[,.(source,total,size)])
inputs <- fread("../investigations/contacts/results/map_files.tsv")
input <- trial$source
expected <- inputs[path==input]
stopifnot(nrow(expected)==1L,expected$bytes==trial$source_bytes)
fingerprint <- function() {
    sha <- digest::digest(file=input,algo="sha256")
    cat("5 kb input",input,sha,"\n")
    stopifnot(sha==expected$sha256,file.size(input)==expected$bytes)
}
# Zoomify takes an input file and a separate destination. Balance opens
# its map for writing, so it sees only the resulting private candidate.
fingerprint()
map <- file.path(tempdir(),paste0(sample_id,".cool"))
mask <- file.path(tempdir(),"mask.u8")
stopifnot(!file.exists(map),!identical(input,map))
writeBin(as.raw(grid$common),mask)
cat("Reference program",digest::digest(file=script,algo="sha256"),"\n")

# Use the original lab25.py arguments, keeping --threads 1 and hictk
# release defaults. The 37c implementation specifies the defaults explicitly.
tool <- function(args) {
  cat(hictk,paste(args,collapse=" "),"\n")
  status <- system2(hictk,shQuote(as.character(args)))
  if(status!=0L) stop("Conversion failed at ",args[1]," for ",sample_id)
}
tool("--version")
tool(c("zoomify",input,map,"--resolutions","25000","--no-copy-base-resolution",
       "--tmpdir",tempdir()))
fingerprint()
tool(c("balance","ice",map,"--mode","gw","--in-memory","--threads","1",
       "--name","GW_ICE","--rescale-weights","--tmpdir",tempdir()))

# Compare the full pixel tuple stream with the 5 kb observations, then
# replay the independent historical network functions for this map.
cat(python,"-B -u",script,sample_id,map,mask,"\n")
status <- system2(python,c("-B","-u",shQuote(c(script,sample_id,map,mask))))
fingerprint()
if(status!=0L) stop("Reference network failed for ",sample_id)
cat("Reference checks completed for",sample_id,"\n")
