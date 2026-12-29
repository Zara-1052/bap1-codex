# 44_valleys/section_44a_control_counts.R
# How can we define low modification without using the test pools?
# Unit: one mm10 CpG, with read counts pooled in one half of the controls.
# Inputs: 01a pool metadata, 01b reference positions and 01c integer counts.
# Outputs: 44_valleys/controls/chr*.bin and tables/controls.tsv
# Working directory: research/R
# Rscript 44_valleys/section_44a_control_counts.R

source("shared/measurements.R")
source("shared/age_effects.R")
tables <- "44_valleys/tables"
controls <- "44_valleys/controls"
for (path in c(tables,controls)) dir.create(path,recursive=TRUE,showWarnings=FALSE)
pools <- dna_pools()
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. A discovery half has one female and one male control pool. Use
# suffix at P12 and sequencing batch in adults. Keep the other half
# aside for estimating the genotype effect.
control <- subset(pools,condition=="control")
control$half <- control$batch
first_age <- control$stage == "P12"
control$half[first_age] <- as.integer(sub(".*-","",control$sample_id[first_age]))
control$source <- paste(control$stage,control$half,sep="_")
stopifnot(all(table(control$source,control$sex)==1),
          identical(control$half,rep(1:2,4)))
print(control)

# 2. Modified includes all calls labeled modC. The denominator excludes
# reads without a classified cytosine. Segmentation can use sites with
# no call in a mutant or the other half.
control_pair <- function(raw, ids) {
  stopifnot(all(ids %in% dimnames(raw)[[2]]),length(ids)==2L)
  modified <- raw[,ids[1],"num_modC"] + raw[,ids[2],"num_modC"]
  unmodified <- raw[,ids[1],"num_C"] + raw[,ids[2],"num_C"]
  depth <- modified + unmodified
  stopifnot(!anyNA(depth), all(modified >= 0 & modified <= depth))
  data.frame(depth, modified)
}
example <- read_counts("P12","chr19")
first_pair <- control$sample_id[control$source=="P12_1"]
print(head(control_pair(example,first_pair)))

# 3. Preserve the original little-endian integer columns in the order
# pos, then depth and modified count for P12_1, P12_2, adult_1 and adult_2.
combine_chromosome <- function(chr) {
  position <- read_sites(chr)$pos
  stopifnot(all(diff(position)>0))
  values <- list(pos=position)
  record <- list()
  for (age in c("P12","adult")) {
    raw <- read_counts(age,chr)
    stopifnot(nrow(raw)==length(position))
    for (half in 1:2) {
      group <- paste(age,half,sep="_")
      ids <- control$sample_id[control$source==group]
      paired <- control_pair(raw,ids)
      values[[group]] <- as.matrix(paired)
      record[[group]] <- data.frame(chrom=chr,reference=length(position),source=group,
        pools=paste(ids,collapse=","),covered=sum(paired$depth >= 5L),
        total=sum(paired$depth),modified=sum(paired$modified))
    }
  }
  file <- file.path(controls,paste0(chr,".bin"))
  x <- do.call(cbind,values)
  writeBin(as.integer(x),file,size=4L,endian="little")
  stopifnot(identical(as.integer(x),readBin(file,integer(),n=length(x),size=4L,endian="little")))
  summary <- do.call(rbind,record)
  summary$sha256 <- digest::digest(file=file,algo="sha256",serialize=FALSE)
  summary$bytes <- file.size(file)
  cat(chr,nrow(x),"CpGs in four discovery halves\n")
  summary
}
records <- parallel::mclapply(autosomes,combine_chromosome,mc.cores=workers)
if (!all(vapply(records,is.data.frame,TRUE))) stop("Inspect chromosome failure in records")
manifest <- do.call(rbind,records)
data.table::fwrite(manifest,file.path(tables,"controls.tsv"),sep="\t",quote=FALSE)
cat("Saved pooled controls in",controls,"\n")
