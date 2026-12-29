# 78_cortical_tet/section_78a_probe_measurements.R
# Which adult cortical samples and probes have bACE and BS beta values?
# Unit: an individual MM285 probe on one array.
# Inputs: local GSE271375 SOFT, tet1.csv.gz and mm10 MM285 manifest from 70a.
# Outputs: 78_cortical_tet/tables/{betas,manifest}.rds, samples.tsv,
# beta_summary.tsv, unmatched_betas.tsv.gz and unmatched_manifest.tsv.gz
# Working directory: research/R
# Rscript 78_cortical_tet/section_78a_probe_measurements.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/array_inputs.R")
source("shared/geo_records.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
dir.create(array_tables,recursive=TRUE,showWarnings=FALSE)
inputs <- array_input()
soft <- geo_samples(file.path(inputs,"GSE271375_samples.soft"))
beta_file <- file.path(inputs,"tet1.csv.gz")
manifest_file <- file.path(inputs,"manifest.tsv.gz")
per_array <- 296070L

# 1. Two chemical readouts per mouse, eight mice in each group.
# The title and description use HxD, the processed names use Hxd.
# Keep both. A later check evaluates whether the numbers correspond.
titles <- unname(vapply(soft,geo_field,"","title"))
description <- unname(vapply(soft,geo_field,"","description"))
pattern <- "^Tet1, Cortex, (BS|bACE), (WT|KO|HxD) Rep([1-8])$"
stopifnot(all(grepl(pattern,titles)))
samples <- data.frame(gsm=names(soft),title=titles,description,
            genotype=sub(pattern,"\\2",titles),n=as.integer(sub(pattern,"\\3",titles)),
            assay=sub(pattern,"\\1",titles),tag=sub("HxD","Hxd",description))
stopifnot(all(samples$description==paste0(samples$genotype,samples$n,"_",samples$assay)),
          nrow(samples)==48L,!anyDuplicated(samples$tag))
print(table(samples$genotype,samples$assay))
write_precise(samples,file.path(array_tables,"samples.tsv"))

# 2. Read one sample block at a time. The first array establishes
# the index order. Match by full ID rather than assuming that every
# subsequent block uses the same order. Retain missing beta values.
beta_blocks <- function(path,size,samples) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  header <- readLines(stream,1L)
  values <- list()
  summary <- list()
  for (i in seq_len(nrow(samples))) {
    lines <- readLines(stream,size)
    if (length(lines)!=size) stop("Short sample block ",i," at row ",length(lines))
    block <- data.table::fread(text=paste(c(header,lines),collapse="\n"),sep=",",
                         na.strings="NA",data.table=FALSE,showProgress=FALSE)
    tag <- unique(block$Sample)
    stopifnot(nrow(block)==size,length(tag)==1L,tag %in% samples$tag,!tag %in% names(values),
              !anyDuplicated(block$ProbeID),!anyNA(block$ProbeID))
    if (i==1L) ids <- block$ProbeID
    j <- match(ids,block$ProbeID)
    if (anyNA(j)) stop("Probe absent from ",tag," ",ids[which(is.na(j))[1]])
    # Retain the stored float32 measurement in an R numeric vector.
    y <- float32(block$Betas[j])
    stopifnot(all(is.na(y) | (is.finite(y) & y>=0 & y<=1)))
    values[[tag]] <- y
    quantiles <- quantile(y,c(0,.25,.5,.75,1),type=7L,na.rm=TRUE,names=FALSE)
    summary[[tag]] <- data.frame(block=i,tag,available=sum(is.finite(y)),missing=sum(is.na(y)),
         reordered=sum(j!=seq_along(j)),mean=mean(y,na.rm=TRUE),sd=sd(y,na.rm=TRUE),
         min=quantiles[1],q25=quantiles[2],median=quantiles[3],q75=quantiles[4],max=quantiles[5])
    cat(i,tag,sum(is.finite(y)),"measured values\n")
  }
  stopifnot(length(readLines(stream,1L))==0L,setequal(names(values),samples$tag))
  list(measurements=data.frame(Probe_ID=ids,values,check.names=FALSE),summary=bind_rows(summary))
}
arrays <- beta_blocks(beta_file,per_array,samples)
betas <- arrays$measurements
print(head(betas[,1:5]))
saveRDS(betas,file.path(array_tables,"betas.rds"))
write_precise(arrays$summary,file.path(array_tables,"beta_summary.tsv"))

# 3. Some assay IDs do not exist in this mouse manifest. Preserve
# both directions of the join before making any quality selections.
columns <- c("CpG_chrm","CpG_beg","CpG_end","Probe_ID","address_A","target","mapQ_A","mapQ_B","type")
manifest <- data.table::fread(manifest_file,sep="\t",select=columns,na.strings="NA",
        data.table=FALSE) %>% rename(chrom=CpG_chrm,start=CpG_beg,end=CpG_end)
stopifnot(!anyDuplicated(manifest$Probe_ID))
not_in_manifest <- anti_join(betas["Probe_ID"],manifest,by="Probe_ID")
not_in_betas <- anti_join(manifest,betas["Probe_ID"],by="Probe_ID")
cat(nrow(manifest),"manifest rows,",sum(manifest$target=="CG",na.rm=TRUE),"CG targets\n")
cat(nrow(not_in_manifest),"unmatched processed probes,",nrow(not_in_betas),"unused manifest entries\n")
print(head(not_in_manifest))
print(head(not_in_betas))
write_precise(not_in_manifest,file.path(array_tables,"unmatched_betas.tsv.gz"))
write_precise(not_in_betas,file.path(array_tables,"unmatched_manifest.tsv.gz"))
saveRDS(manifest,file.path(array_tables,"manifest.rds"))
cat("Full array measurements in",array_tables,"\n")
