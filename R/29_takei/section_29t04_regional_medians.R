# 29_takei/section_29t04_regional_medians.R
# Which fluorescence signals and nuclear positions characterize a 200 kb region?
# Unit is one cell type by region in one animal or both animals pooled.
# Inputs are the labels in 29t01, field roster in 29t03 and retained single spots.
# Outputs are tables/replicate_1.rds, replicate_2.rds and both_replicates.rds.
# Working directory is research/R
# Rscript 29_takei/section_29t04_regional_medians.R

library(data.table)
setDTthreads(4L)
source("29_takei/regional_summary.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
out <- "29_takei/tables"
fields <- fread(file.path(out,"fields.tsv"))
singlets <- readRDS(file.path(out,"singlets.rds"))
loci <- readRDS(file.path(out,"loci.rds"))
bins <- readRDS(file.path(out,"bins.rds"))
grid <- profile_grid(bins)

# 29t04.1  Assign spots without inspecting the measured channels ----
# Every nucleus has its own denominator inside each regional profile.
# A larger number of detected copies then affects the raw spot fraction
# more than the equal-cell fraction.
design <- vector("list",nrow(fields))
for (i in seq_len(nrow(fields))) {
  path <- file.path(study,"spots",fields$file[i])
  r <- fields$rep[i]
  f <- fields$fov[i]
  stopifnot(sha256(path)==fields$sha[i])
  design[[i]] <- field_design(path,singlets[rep==r & fov==f],loci,bins)
  cat("Replicate",r,"field",f,"with",length(design[[i]]$group),"profiled spots\n")
}

# 29t04.2  Inspect one region in the first replicate ----
# Calculate the median before thresholding. Keep every DNA spot from
# these cells and labels, including spots without an allele cluster.
first <- regional_layout(design[fields$rep==1L],grid)
me2 <- field_values(first$fields,"H3K27me2")
region <- which(grid$cell_type=="Granule" & grid$bin_id=="chr1-g15")
example <- data.table(intensity=me2[first$group==region],weight=first$weights[first$group==region])
print(head(example))
print(example[,.(spots=.N,cells=sum(weight),median=median(intensity),
                 above=mean(intensity>1.5),equal_cell=sum(weight*(intensity>1.5))/first$cells[region])])
inspection <- regional_marker(me2,"H3K27me2",first)
stopifnot(inspection$H3K27me2[region]==float32(median(example$intensity)))

# 29t04.3  Repeat for all channels and count joint events ----
# The pooled median uses all individual intensities. It cannot be
# calculated from the two replicate medians alone.
for (r in c(1L,2L,0L)) {
  sample <- profile_names[r+1L]
  layout <- if (r==1L) first else regional_layout(design[fields$rep==r | r==0L],grid)
  columns <- list(spots=layout$spots,cells=layout$cells)
  for (marker in channels) {
    y <- field_values(layout$fields,marker)
    estimates <- regional_marker(y,marker,layout)
    columns <- c(columns,estimates)
    if (marker=="H3K27me2") di <- y>1.5
    if (marker=="H3K27me3") tri <- y>1.5
    if (marker=="H3K27ac") ac <- y>1.5
    cat(sample,marker,sum(is.na(y)),"missing,",sum(is.finite(estimates[[marker]])),"observed regions\n")
  }
  trimethylation <- coincidence(di,tri,"tri",layout)
  acetylation <- coincidence(di,ac,"ac",layout)
  signals <- as.data.table(c(columns,trimethylation,acetylation))
  result <- as.data.frame(cbind(grid,signals),check.names=FALSE)
  stopifnot(!anyDuplicated(result[c("cell_type","bin_id")]))
  target <- file.path(out,paste0(sample,".rds"))
  saveRDS(result,target)
  cat("Saved",nrow(result),"profiles and",sum(result$spots),"spots in",target,"\n")
}

