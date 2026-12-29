# 58_evoc/section_58a_expected_sums.R
# What must the two genomic strands add up to in each evoC library?
# Unit: a sampled mm10 CpG, one pool and one of five integer fields.
# Inputs: 56a shared panel and coordinates, 01b–c grids, 45a library order,
# original P12 and adult modality quant export records.
# Outputs: 58_evoc/request/{spec.json,sites.tsv.gz,merged.rds,sources.tsv}
# Working directory: research/R
# Rscript 58_evoc/section_58a_expected_sums.R

source("shared/measurements.R")
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
root <- "58_evoc/request"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
sites <- "56_direction/tables/sites.tsv.gz"
panel <- readRDS("56_direction/tables/em_panel.rds")
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
stages <- c("adult","P12")
folders <- c(adult="quant_CG_adult",P12="bigwig/quant_CG")
fields <- c("num_mc","num_hmc","num_modc","num_c","num_total")
chromosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
hash <- function(f) digest::digest(file=f,algo="sha256")
target <- read.delim(sites)
stopifnot(identical(unique(target$chrom),chromosomes),!anyDuplicated(target),
  identical(panel$chrom,target$chrom),all(panel$pos0==target$base-1L),
  identical(libraries$offset,0:15),nrow(panel)==211420L)

# 1. Identify both merged releases. These commands tell us which
# source stores to ask for. The external paths are recorded metadata.
source_record <- function(stage) {
  files <- list.files(file.path(repos,folders[stage]),pattern="^modality_metadata_.*[.]json$",full.names=TRUE)
  if (length(files)!=1) stop("Ambiguous quant export for ",stage)
  meta <- jsonlite::read_json(files,simplifyVector=TRUE)
  args <- scan(text=meta$command,what="",quiet=TRUE)
  ids <- libraries$sample_id[libraries$stage==stage]
  store <- args[match("--zarr-path",args)+1L]
  stopifnot(identical(args[2:3],c("export","quant")),!"--disable-strand-merging" %in% args,
    endsWith(store,"GRCm38_primary_assembly.dedup.CG.zarrz"),
    setequal(sub("[.].*$","",basename(meta$output_files)),ids))
  data.frame(stage,file=store,record=files,sha256=hash(files),version=meta$modality_version)
}
sources <- do.call(rbind,lapply(stages,source_record))
print(sources[c("stage","version","sha256")])
write_precise(sources,file.path(root,"sources.tsv"))

# 2. Preserve the row number in the request, even for dyads that
# qualified through two sampling routes. Both use the forward C.
on_chromosome <- function(chr) {
  i <- which(panel$chrom==chr)
  pos <- read_sites(chr)$pos
  index <- match(panel$pos0[i],pos)
  bad <- which(is.na(index))
  if (length(bad)) stop("No original call at ",chr," ",panel$pos0[i[bad[1L]]])
  x <- array(0L,c(length(i),nrow(libraries),length(fields)),
             dimnames=list(NULL,libraries$sample_id,fields))
  for (stage in stages) {
    counts <- read_counts(stage,chr)
    ids <- libraries$sample_id[libraries$stage==stage]
    stopifnot(identical(tolower(dimnames(counts)[[3]]),fields),
              identical(dimnames(counts)[[2]],ids))
    x[,ids, ] <- counts[index, , ,drop=FALSE]
  }
  depth <- x[, ,"num_modc"]+x[, ,"num_c"]
  stopifnot(min(x)>=0,max(x)<2^31,all(depth>0),all(depth<=x[, ,"num_total"]),
            all(x[, ,"num_mc"]+x[, ,"num_hmc"]<=x[, ,"num_modc"]))
  cat(chr,length(i),"merged targets\n")
  list(index=i,counts=x)
}
parts <- parallel::mclapply(chromosomes,on_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1L]]])
merged <- array(0L,c(nrow(panel),nrow(libraries),length(fields)),
                dimnames=list(NULL,libraries$sample_id,fields))
for (part in parts) merged[part$index, , ] <- part$counts
print(panel[1,c("chrom","pos0","start","tail","background")])
print(merged[1, , ])
print(apply(merged,3,sum))
saveRDS(merged,file.path(root,"merged.rds"))

# 3. One expected digest per library. Hash each site followed by its
# five fields in order as little-endian four-byte unsigned counts.
expected <- function(sample) {
  raw <- writeBin(as.integer(t(merged[,sample, ])),raw(),size=4L,endian="little")
  digest::digest(raw,algo="sha256",serialize=FALSE)
}
records <- lapply(stages,function(stage) {
  ids <- libraries$sample_id[libraries$stage==stage]
  list(stage=stage,file=sources$file[sources$stage==stage],samples=ids,
       expected=unname(vapply(ids,expected,"")))
})
spec <- list(panel=hash(sites),targets=nrow(panel),fields=fields,datasets=records)
jsonlite::write_json(spec,file.path(root,"spec.json"),auto_unbox=TRUE,pretty=TRUE)
dest <- file.path(root,"sites.tsv.gz")
if (!file.exists(dest)) stopifnot(file.copy(sites,dest))
stopifnot(hash(dest)==spec$panel)
cat("Saved",length(merged),"merged counts and the ordered request in",root,"\n")
