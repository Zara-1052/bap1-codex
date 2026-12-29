# 38_gene_contacts/section_38w3_gene_viewer.R
# How can a reader follow a gene from its ranked intervals to the four pool comparisons?
# Unit  one embedded record of 57 numbers per measured interval
# Inputs  38w1 position table, gene index and the local browser template
# Outputs  38_gene_contacts/genes.html, tables/viewer/rendered.tsv
# Working directory  research/R
# Rscript 38_gene_contacts/section_38w3_gene_viewer.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
chapter <- "38_gene_contacts"
input <- file.path(chapter,"tables/viewer")
template <- file.path(chapter,"viewer/gene_profile.html.in")
destination <- file.path(chapter,"genes.html")
positions <- readRDS(file.path(input,"positions.rds"))
index <- fread(file.path(input,"gene_index.tsv.gz"),na.strings="NA")
example <- "Ank3"

# 38w3.1  Carry the searchable labels, chromosome spans and measured rows --
# A gene's first row plus its bin count identifies one contiguous part
# of the browser payload. The table of measured positions is separate
# from the full span. Show explicitly where the example's data begin.
keys <- c("symbol","gene_id","chrom","start","end","strand","gene","bins","row",
          "fifth","n_per_tail","CPM_granule","gene_RNA_adult_log2fc","rna_version_equal",
          "adult_H_gap","adult_T_gap")
lookup <- index[, ..keys]
labels <- positions$libraries$sample_id
values <- positions$values
stopifnot(all(rep(lookup$symbol,lookup$bins)==positions$rows$name),
          all(rep(lookup$gene,lookup$bins)==positions$rows$gene), !anyDuplicated(lookup$gene_id),
          all(lookup$row==c(0,head(cumsum(lookup$bins),-1L))),sum(lookup$bins)==nrow(values),
          identical(positions$libraries$offset,0:15), ncol(values)==57L)
print(lookup[symbol==example])

# 38w3.2  Encode one continuous array and verify the example in isolation --
# Each row has 228 bytes. Three bytes give four Base64 characters.
# Full rows need no padding, so the viewer can read one gene by offset.
bytes <- writeBin(as.vector(t(values)),raw(),size=4L,endian="little")
payload <- base64enc::base64encode(bytes)
stride <- (ncol(values) * 4L * 4L) %/% 3L
stopifnot(stride==304L,nchar(payload,type="bytes")==nrow(values)*stride)
one <- lookup[symbol==example]
encoded <- substr(payload,one$row*stride+1L,(one$row+one$bins)*stride)
decoded <- readBin(base64enc::base64decode(encoded),"numeric",n=one$bins*57L,size=4L,endian="little")
data <- matrix(decoded,ncol=57L,byrow=TRUE,dimnames=list(NULL,colnames(values)))
stopifnot(all(data[,10:57]==values[one$row+seq_len(one$bins),10:57]))
print(data[3,c("offset","n","tier","P20","P21","H0","M0","T0")])

# 38w3.3  Render without web requests or a server ---------------------------
# The template draws the selected gene and constructs the export in
# the browser. Section 38w2 exposes the same arithmetic entirely in R.
meta <- list(genes=lookup,libraries=labels,fields=colnames(values),stride=stride)
json <- as.character(jsonlite::toJSON(meta,auto_unbox=TRUE,na="null",digits=NA))
json <- gsub("<","\\u003c",json,fixed=TRUE)
doc <- readLines(template,encoding="UTF-8")
stopifnot(sum(grepl("@@LIBRARY@@",doc,fixed=TRUE))==1L,
          sum(grepl("@@RECORDS@@",doc,fixed=TRUE))==1L)
doc <- sub("@@LIBRARY@@",json,doc,fixed=TRUE)
doc <- sub("@@RECORDS@@",payload,doc,fixed=TRUE)
stopifnot(!any(grepl("@@",doc,fixed=TRUE)))
writeLines(doc,destination,useBytes=TRUE)
artifacts <- c(file.path(input,c("positions.rds","gene_index.tsv.gz")),template,destination)
files <- data.table(file=artifacts,bytes=file.size(artifacts),
    sha256=vapply(artifacts,function(x) digest::digest(file=x,algo="sha256"),""))
print(files)
fwrite(files,file.path(input,"rendered.tsv"),sep="\t")
cat("Saved",destination,"with",nrow(lookup),"genes and",nrow(values),"measured intervals\n")
