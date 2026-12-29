# 29_raw/section_29r10_me3_test_families.R
# Which intervals and samples define the H3K27me3 count-based tests?
# Unit    an active H2AK119ub window, a historical H3K27ac interval, a reference peak, or a 10 kb tile
# Inputs  29a2 historical and reference intervals, 29b1–2 active sites, 04 lengths, 20a and 29c09–12 libraries
# Outputs 29_raw/tables/precision/ region sets, 10 kb eligibility and interleaved age-specific sample rosters
# From research/R in mariner_env run
# Rscript 29_raw/section_29r10_me3_test_families.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- file.path(raw_root,"precision")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
legacy <- "29_polycomb/tables/legacy"
ub <- landmark_set("ub","local",use="all")
calls <- fread("03_regions/tables/ub.tsv.gz")
previous <- fread(file.path(legacy,"original_me3_ac.tsv.gz"))
late <- fread(file.path(legacy,"late_reference.tsv.gz"))
sizes <- fread("04_reference/tables/sequence.tsv")
masks <- readRDS(file.path(study_tables,"masks.rds"))
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character",na.strings="NA")
tile_width <- 10000L

# 29r10.1  Define three distinct region sets before looking at counts ----
# Use every eligible control-acetylated summit, irrespective of its
# change. Overlapping windows remain in the BH family. The 4,752
# primary sites form a subset identified after fitting this family.
active <- ub[epi_ac==TRUE,.(landmark,chrom,start=center-2000L,end=center+2001L,center,
                          direction,held,epi_me3,epi_me3_mut,me3_d,e_me3_d)]
active[,overlap:=touching(active,active)-1L]
stopifnot(nrow(active)==9132L,sum(active$direction=="gain")==5037L,min(active$overlap)==0L)
print(active[,.(n=.N,overlapping=sum(overlap>0)),by=direction])

# Keep the full historical peak width, including long peaks. Index
# before masking and recover the ten-digit handoff of the earlier
# Fold and FDR columns for the historical sign checks.
previous[,landmark:=paste0("legacy_",.I-1L)]
historic <- previous[clean==TRUE,.(landmark,chrom,start,end,center,width,Fold,FDR)]
historic[,c("Fold","FDR"):=lapply(.SD,function(v)as.numeric(sprintf("%.10g",v))),.SDcols=c("Fold","FDR")]
points <- centered_region(calls[clean & valid_summit & direction=="gain"],0L)
historic[,gain_summit:=touching(historic,points)>0L]
stopifnot(nrow(historic)==17747L,sum(historic$gain_summit)==4961L)

# The endpoint benchmark comes from late peaks. Learn it only in
# the training chromosomes, with a second version that removes all
# reference windows touching any active summit window.
reference <- late[,.(landmark=paste0("reference_",.I-1L),chrom,start=center-2000L,end=center+2001L,
                     center,held,also_P60,active_reference)]
reference[,near_active:=touching(reference,active)>0L]
stopifnot(sum(!reference$held)==11393L)
print(reference[,.(n=.N,disjoint=sum(!near_active)),by=held])
populations <- list(active=active,historic=historic,reference=reference)
stopifnot(!anyDuplicated(unlist(lapply(populations,"[[","landmark"))))
saveRDS(populations,file.path(out,"populations.rds"))

# 29r10.2  Define the background used only for TMM offsets ----
# Discard incomplete chromosome tails, blacklisted tiles, assembly
# gaps and any tile intersecting any of the three region sets.
lengths <- setNames(sizes$length[match(autos,sizes$chrom)],autos)
grid <- rbindlist(lapply(autos,function(chr) {
  left <- (seq_len(lengths[[chr]]%/%tile_width)-1L)*tile_width
  data.table(chrom=chr,start=left,end=left+tile_width)
}))
grid[,clean:=clear_of_masks(grid,masks)]
for (name in names(populations)) {
  overlaps <- touching(grid,populations[[name]])
  grid[,(name):=overlaps>0L]
}
grid[,background:=clean & !active & !historic & !reference]
print(grid[,.(n=.N,eligible=sum(background),masked=sum(!clean))])
stopifnot(sum(grid$background)==191429L)
saveRDS(grid,file.path(out,"genomic_grid.rds"))

# 29r10.3  Interleave control and mutant before counting pairs ----
# Dates, ages and sex must agree within each numbered pair. The
# adult series contains only males. P12 has three female pairs and
# one male pair. An unadjusted age comparison would conflate them.
for (stage in c("early","adult")) {
  roster <- fread(file.path(study_tables,paste0("fragment_depth_",stage,".tsv")))[order(rep,condition)]
  metadata <- public[match(roster$label,public_name)]
  stopifnot(identical(metadata$public_name,roster$label),all(metadata$tissue=="cerebellum"),
       all(endsWith(metadata$xml_title,"control")==(roster$condition=="ctrl")),
       all(roster$rep==rep(1:4,each=2L)),all(roster$condition==rep(c("ctrl","mut"),4)))
  x <- cbind(roster[,.(key,label,condition,rep,role,path,sha256,expected,map30,unique)],
             metadata[,.(run_accession,age,collection_date,sex,xml_title,tissue)])
  pairs <- x[,.(n=.N,metadata=uniqueN(paste(age,collection_date,sex))),by=rep]
  stopifnot(all(pairs$n==2L & pairs$metadata==1L),all(x$age==roster$age),all(x$sex==roster$sex))
  if (stage=="early") stopifnot(all(x$age=="P12"),sum(x$sex=="female")==6L,uniqueN(x$collection_date)==2L)
  if (stage=="adult") stopifnot(identical(x$key,x$run_accession),all(x$age==rep(c("P68","P50","P61","P61"),each=2)),
                               all(x$sex=="male"),uniqueN(x$collection_date)==3L)
  print(x[,.(key,condition,rep,age,sex,collection_date,map30,unique)])
  write_precise(x,file.path(out,paste0("raw_",stage,"_samples.tsv")))
}
cat("Saved three region families and two complete sample rosters under",out,"\n")
