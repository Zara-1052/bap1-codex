# Rscript verification/contacts/regenerate_37_lab.R from research/R
# Repeat the reference conversion and network calculation for one map
# in a private R tempdir. Run once per BAP1_25_SAMPLE in the source table.
# Each R process holds just one 5 kb clone and one 25 kb candidate.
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
input <- file.path(tempdir(),"source_input.cool")
map <- file.path(tempdir(),paste0(sample_id,".cool"))
mask <- file.path(tempdir(),"mask.u8")
stopifnot(!file.exists(input),!file.exists(map),
          file.copy(trial$source,input,overwrite=FALSE),
          file.size(input)==trial$source_bytes)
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
tool(c("balance","ice",map,"--mode","gw","--in-memory","--threads","1",
       "--name","GW_ICE","--rescale-weights","--tmpdir",tempdir()))

# Compare the full pixel tuple stream with the 5 kb observations, then
# replay the independent historical network functions for this map.
cat(python,"-B -u",script,sample_id,map,mask,"\n")
status <- system2(python,c("-B","-u",shQuote(c(script,sample_id,map,mask))))
if(status!=0L) stop("Reference network failed for ",sample_id)
cat("Reference checks completed for",sample_id,"\n")
