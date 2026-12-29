# 81_joint_sites/section_81c_joint_support.R
# Does measuring both kinds of cytosine change which regions can be evaluated?
# Unit: a fixed interval and its center, flanks or full-width span.
# Inputs: 81a combined-track measurements and 81b lab CpG profiles.
# Outputs: 81_joint_sites/tables/{band_support.tsv,band_counts.rds,paired_example.tsv}
# plus 81_joint_sites/zones/<band>.rds
# Working directory: research/R
# Rscript 81_joint_sites/section_81c_joint_support.R

suppressPackageStartupMessages(library(dplyr))
source("81_joint_sites/band_profiles.R")
folder <- file.path(joint_root,"zones")
dir.create(folder,showWarnings=FALSE)
regions <- region_key()
zones <- names(discord_zones)
data.table::setDTthreads(1L)

# 1. Check chromosome and row names before combining measured
# positions from different assays. One chromosome is sufficient to
# trace the example. Coverage can differ between CG and CAC.
first <- read_joint_chromosome("chr1")
example <- first[first$row==0L,c("row","zone","width","nCG","nCG5","M8","H8","T8",
                "nCAC","CAC_ctrl","CAC_mut","nCC","CC_ctrl","CC_mut")]
print(example)
write_precise(example,file.path(joint_tables,"paired_example.tsv"))
# 2. Restore the original ordering by stable row ID, not by center.
# The six inner bands, together, must account for the region.
measurements <- data.table::rbindlist(lapply(autosomes,read_joint_chromosome))
counts <- support <- list()
count_fields <- c("nCG","nCAC","nCC","nCTC","nother_CA","nCG5","width","readable","readCG")
for (band in zones) {
  data <- as.data.frame(measurements[zone==band])
  data <- data[order(data$row), ]
  data$zone <- NULL
  rownames(data) <- NULL
  if (!identical(data$row,regions$row)) stop("Mismatched row ID in ",band)
  counts[[band]] <- data[count_fields]
  saveRDS(data,file.path(folder,paste0(band,".rds")))
  support[[band]] <- data.frame(zone=band,n=nrow(data),median_CG=median(data$nCG),median_CAC=median(data$nCAC),
       missing_CG=sum(data$nCG==0L),missing_CAC=sum(data$nCAC==0L),joint=sum(data$nCG>0L & data$nCAC>0L))
  cat(band,nrow(data),"locations\n")
}
sum_inner <- Reduce(`+`,counts[1:6])
stopifnot(all(sum_inner==counts$region))
result <- bind_rows(support)
print(result)
saveRDS(counts,file.path(joint_tables,"band_counts.rds"))
write_precise(result,file.path(joint_tables,"band_support.tsv"))
cat("Saved the ten spatial profiles under",folder,"\n")
