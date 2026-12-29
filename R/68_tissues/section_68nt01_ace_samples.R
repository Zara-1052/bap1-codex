# 68_tissues/section_68nt01_ace_samples.R
# Which samples provide an independent measurement of hydroxymethylation?
# Unit: one GEO sample record or one published pooled ACE-seq map.
# Inputs: GSE116016 SOFT metadata and the three cg tables in downloads/nanopore.
# Outputs: 68_tissues/tables/ace_samples.tsv and ace_sources.tsv.
# Working directory: research/R
# Rscript 68_tissues/section_68nt01_ace_samples.R

source("68_tissues/ace_inputs.R")
dir.create(tissue_tables,recursive=TRUE,showWarnings=FALSE)
name <- "GSE116016.soft"
url <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116016&targ=all&form=text&view=full"
expected <- c(267374655,276322790,311551398)

# 1. Keep the six individual records and their full processing notes.
# The two entries per condition do not supply separate site tables.
lines <- readLines(file.path(nano_downloads,name),warn=FALSE)
stopifnot("!Series_pubmed_id = 30295673" %in% lines)
starts <- which(startsWith(lines,"^SAMPLE = "))
samples <- do.call(rbind,lapply(seq_along(starts),function(i) {
  end <- if (i==length(starts)) length(lines) else starts[i+1]-1L
  block <- lines[starts[i]:end]
  get <- function(field) paste(soft_values(block,field),collapse=" | ")
  data.frame(sample=sub("^.* = ","",block[1]),title=get("title"),
       description=get("characteristics_ch1"),processing=get("data_processing"),file=get("supplementary_file_1"))
}))
print(samples[c("sample","title","file")])
stopifnot(nrow(samples)==6L,all(grepl("mm9",samples$processing)),all(samples$file=="NONE"),
          !anyDuplicated(samples$sample))
write_precise(samples,file.path(tissue_tables,"ace_samples.tsv"))

# 2. Recover the exact series URLs and verify the three existing files
# in place. Both ESC preparations remain as assay controls.
links <- sub("!Series_supplementary_file = ","",grep("^!Series_supplementary_file = ",lines,value=TRUE))
links <- sub("^ftp://","https://",links)
files <- list(hash_input(name,url))
for (i in seq_along(ace_names)) {
  file <- ace_file(ace_names[i])
  address <- links[endsWith(links,file)]
  stopifnot(length(address)==1L,file.size(file.path(nano_downloads,file))==expected[i])
  files[[i+1L]] <- hash_input(file,address)
}
sources <- do.call(rbind,files)
write_precise(sources,file.path(tissue_tables,"ace_sources.tsv"))
cat("Saved",nrow(sources),"source registrations in",tissue_tables,"\n")
