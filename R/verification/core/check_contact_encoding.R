# Rscript verification/core/check_contact_encoding.R
# Test whether the historical NumPy arrays can be reconstructed byte for
# byte from independently computed results, even if the caches are retired.
# No array is read from or written to the original working directory.
source("32_promoters/promoter_profiles.R")
folder <- "32_promoters/tables"
archive <- read.delim("verification/core/contact_file_versions.tsv",check.names=FALSE)
selected <- subset(archive,endsWith(source,".npy"))
stopifnot(nrow(selected)==240L,!anyDuplicated(selected$source))
genes <- readRDS(file.path(folder,"annotated_genes.rds"))
output <- Sys.getenv("BAP1_RECOVER_CONTACTS","")
stopifnot(!nzchar(output) || dir.exists(output))
# NumPy supplies the v1.0 writer, integer width and C row order. Each
# file is reduced to its digest before reading the next library.
encoder <- reticulate::py_run_string("
import numpy as np
import hashlib, io
from pathlib import Path
def encode_contact(a,kind,output,relpath,reference):
    x = np.ascontiguousarray(a,dtype=kind)
    if kind=='<f4':
        x[np.isnan(x)] = np.nan
    buf = io.BytesIO()
    np.save(buf,x,allow_pickle=False)
    sha = hashlib.sha256(buf.getbuffer()).hexdigest()
    if output and sha==reference:
        dest = Path(output)/relpath
        dest.parent.mkdir(parents=True,exist_ok=True)
        with dest.open('xb') as f:
            f.write(buf.getbuffer())
    return sha
",local=FALSE,convert=FALSE)
recover <- function(name) {
  key <- sub("[.]npy$","",basename(name))
  if (grepl("/maps/",name,fixed=TRUE)) {
    x <- readRDS(file.path(folder,"maps",paste0(key,".rds")))
    stopifnot(all(is.finite(x)),min(x)>=0,max(x)<=65535,all(x==as.integer(x)))
    kind <- "<u2"
  } else {
    parts <- strsplit(key,"_",fixed=TRUE)[[1]]
    x <- array(NA_real_,c(nrow(genes),length(contact_offsets),length(contact_samples)))
    for (chr in paste0("chr",1:19)) {
      i <- which(genes$chrom==chr)
      block <- read_promoter_profiles(file.path(folder,"contacts"),parts[1],parts[2],parts[3],chr)
      stopifnot(identical(dimnames(block)[[1]],genes$name[i]),
                identical(dimnames(block)[[2]],as.character(contact_offsets)),
                identical(dimnames(block)[[3]],contact_samples))
      x[i,,] <- block
    }
    kind <- "<f4"
  }
  expected <- selected$sha256[match(name,selected$source)]
  actual <- reticulate::py_to_r(encoder$encode_contact(x,kind,output,name,expected))
  if (actual!=expected) cat("Encoding differs",name,actual,expected,"\n")
  actual
}
selected$recreated <- vapply(selected$source,recover,"")
selected$matches <- selected$recreated==selected$sha256
print(table(selected$values_checked_in,selected$matches))
if (!nzchar(output)) write.table(selected,"verification/core/contact_encoding.tsv",sep="\t",
                                 quote=FALSE,row.names=FALSE)
stopifnot(all(selected$matches))
cat(sum(selected$bytes),"encoded bytes reconstructed across",nrow(selected),"files\n")
