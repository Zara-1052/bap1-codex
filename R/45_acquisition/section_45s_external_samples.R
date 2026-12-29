# 45_acquisition/section_45s_external_samples.R
# Which cerebellum samples measured 5hmCG directly in the older mouse series?
# Unit: a WGBS or TAB technical library within a 7- or 79-week specimen.
# Inputs: archived GSE140125 SOFT and twelve Bismark files.
# Outputs: 45_acquisition/tables/TAB_sources.tsv and TAB_files.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45s_external_samples.R

source("shared/geo_records.R")
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/acquisition")
tables <- "45_acquisition/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
metadata <- file.path(input,"GSE140125.soft.gz")
samples <- geo_samples(metadata)
cat("GSE140125",file_sha(metadata),length(samples),"deposited samples\n")

# 1. Match age, tissue and assay explicitly. Use only directly deposited
# replicates and retain the technical identifier within each animal.
titles <- vapply(samples,geo_field,"",field="title")
pattern <- "^(7|79)w_cerebellum_rep([12])_(wgbs|techRep([12])_tabSeq)$"
selected <- which(grepl(pattern,titles))
libraries <- lapply(selected,function(i) {
  info <- samples[[i]]
  gsm <- names(samples)[i]
  title <- unname(titles[i])
  parts <- stringr::str_match(title,pattern)
  age <- as.integer(parts[2])
  requirements <- c(paste0("age: ",age," week"),"tissue: cerebellum","strain: C57BL/6J",
                    "gender: male","Genome_build: mm9")
  for (value in requirements) if (!any(grepl(value,info,fixed=TRUE))) stop(gsm," missing ",value)
  url <- sub("^!Sample_supplementary_file_[0-9]+ = ftp:","https:",
             info[startsWith(info,"!Sample_supplementary_file_")])
  stopifnot(length(url)==1L,endsWith(url,".bismark.cov.gz"),startsWith(basename(url),gsm))
  data.frame(gsm,title,week=age,rep=as.integer(parts[3]),assay=if (parts[4]=="wgbs") "WGBS" else "TAB",
             technical=if (is.na(parts[5])) 0L else as.integer(parts[5]),url,file=basename(url),assembly="mm9")
})
manifest <- do.call(rbind,libraries)
print(with(manifest,table(week,rep,assay)))
stopifnot(nrow(manifest)==12L,!anyDuplicated(manifest[c("week","rep","assay","technical")]),
          all(with(manifest,table(week,rep,assay))[,, "TAB"]==2L),
          all(with(manifest,table(week,rep,assay))[,, "WGBS"]==1L))
data.table::fwrite(manifest,file.path(tables,"TAB_sources.tsv"),sep="\t")

# 2. Hash the actual compressed streams. Preserve their manifest order for
# later combining technical replicates at the same CpG.
files <- file.path(input,manifest$file)
manifest$bytes <- file.size(files)
manifest$sha256 <- vapply(files,file_sha,"")
data.table::fwrite(manifest,file.path(tables,"TAB_files.tsv"),sep="\t")
cat("Saved",nrow(manifest),"external libraries in",tables,"\n")
