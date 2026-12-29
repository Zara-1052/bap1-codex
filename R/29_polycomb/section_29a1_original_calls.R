# 29_polycomb/section_29a1_original_calls.R
# Where did the initial H3K27me3 contrast come from?
# Unit    A full acetylated interval or an earlier 401 bp summit, mm10.
# Inputs  Laboratory DiffBind releases, original consensuses, 03a summits and 29c04 masks.
# Outputs 29_polycomb/tables/legacy/ source files, coordinate tests and effect summaries.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a1_original_calls.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/legacy"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
files <- anchor_paths()
masks <- readRDS("29_coding/tables/masks.rds")
ub <- fread("03_regions/tables/ub.tsv.gz")[clean & valid_summit]
source_files <- data.table(name=names(files),path=files,size=file.size(files),sha256=fingerprint(files))
write_precise(source_files,file.path(out,"source_files.tsv"))

# 29a1.1  Verify the fields of the headerless 401 bp table ----
# Only this release lacks its header. The two directional lists
# establish its order and coordinate convention before conversion.
read_call <- function(name) {
  if (name=="dbme3") {
    columns <- names(fread(files["me3ac"],nrows=0))
    x <- fread(files[name],header=FALSE,col.names=columns)
    setnames(x,"seqnames","chrom")
    stopifnot(all(x$width==401L))
    valid <- overlap_flags(x,masks)$clean
    for (sign in c("up","down")) {
      direction <- if (sign=="up") 1 else -1
      regions <- read_intervals(files[paste0("dbme3_",sign)])
      target <- x[FDR<.05 & Fold*direction>0 & valid,..coordinates]
      stopifnot(all(target$chrom==regions$chrom),all(target$start==regions$start),
                all(target$end==regions$end),nrow(target)==nrow(regions))
    }
  } else {
    x <- fread(files[name])
    setnames(x,"seqnames","chrom")
  }
  stopifnot(!anyDuplicated(x,by=coordinates),all(x$end-x$start+1L==x$width),
            all(x[FDR<.05,(Conc_mut-Conc_ctrl)*Fold>0]))
  x[,start:=start-1L]
  x
}
reports <- lapply(setNames(c("me3ac","acac","atacac","dbme3"),c("me3ac","acac","atacac","dbme3")),read_call)
print(head(reports$me3ac[,.(chrom,start,end,Fold,FDR)]))

# 29a1.2  Compare all intervals with each plausible coordinate source ----
# Check the literal BED and each one-base shift. Mere overlap can
# leave much of an interval unmatched, so count exact keys separately.
summary <- function(x,name,label) {
  data.table(source=name,pop=label,n=nrow(x),gain=sum(x$FDR<.05 & x$Fold>0),
    loss=sum(x$FDR<.05 & x$Fold<0),above0=sum(x$Fold>0),below0=sum(x$Fold<0),
    median=median(x$Fold),q10=quantile(x$Fold,.1),q90=quantile(x$Fold,.9))
}
summaries <- coordinates_tested <- list()
for (name in names(reports)) {
  table <- reports[[name]]
  x <- table[chrom %in% autos]
  x <- cbind(x,overlap_flags(x,masks))
  summaries[[name]] <- rbind(summary(table,name,"all"),summary(x,name,"autosomes"),
                            summary(x[clean==TRUE],name,"unmasked_autosomes"))
  mark <- if (name=="dbme3") "me3" else "ac"
  candidates <- c(paste0(c("normal_","P60_","epi_"),mark),paste0("epi_",mark,"_union"))
  for (source in candidates) for (shift in c(0L,-1L,1L)) {
    bed <- read_intervals(files[source])[chrom %in% autos]
    bed[,start:=start+shift]
    key <- function(d) paste(d$chrom,d$start,d$end)
    coordinates_tested[[length(coordinates_tested)+1L]] <- data.table(source=name,compare=source,
      query=nrow(x),ref=nrow(bed),bed_start_plus=shift,exact=sum(key(x) %in% key(bed)),
      overlap=sum(touching(x,bed)>0L))
  }
  if (name=="me3ac") {
    original <- copy(x)
    original[,center:=(start+end-1L)%/%2L]
    for (label in c("gain","loss","other")) {
      hit <- touching(original,centered_region(ub[direction==label],0L))>0L
      summaries[[label]] <- summary(original[clean & hit],name,paste0("clean_with_ub_",label,"_summit"))
    }
  }
}
populations <- rbindlist(summaries)
comparisons <- rbindlist(coordinates_tested)
print(populations)
print(comparisons[exact==query])
write_precise(populations,file.path(out,"legacy_genotype.tsv"))
write_precise(comparisons,file.path(out,"legacy_coordinates.tsv"))
saveRDS(original,file.path(out,"me3_in_ac.rds"))
saveRDS(reports,file.path(out,"reports.rds"))
cat("Saved the original reports and full-width tests in",out,"\n")
