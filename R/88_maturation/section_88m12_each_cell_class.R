# 88_maturation/section_88m12_each_cell_class.R
# Could replacing granule cells with one other mature class explain the spatial response?
# Unit: a pair of cell classes evaluated on their own common positions in a given band.
# Inputs: 88m01 windows, 88m02 CAC counts, 88m03 lab CGs and twelve reference classes.
# Outputs: tables/cg_paired_sites.rds and cac_paired_sites.rds.
# Working directory: research/R
# Rscript 88_maturation/section_88m12_each_cell_class.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/maturation_sites.R")
raw <- subset(load_mature("weights"),comparison=="raw_U")
p <- subset(load_mature("panel"),row %in% raw$row)
cg <- readRDS(file.path(mature_sites,"cg_classes.rds"))
cac <- readRDS(file.path(mature_sites,"cac_lab.rds"))
step <- 2^28
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Use all paired positions in these neighborhoods. No coverage
# requirement on the other ten classes or on younger profiles enters
# here. The support may therefore differ for every pair.
class_cac <- vapply(mature_cells,function(category) {
  d <- readRDS(file.path(mature_sites,paste0("cac_",category,".rds")))
  at_sites(d[,1],d[,2])
},numeric(nrow(cac)))
paired <- function(pos,lab,reference,regions) {
  granule <- reference[,"Granule"]
  sets <- lapply(mature_cells[-1],function(category) {
    values <- cbind(lab,ref=granule,other=reference[,category])
    valid <- complete.cases(values)
    window_profiles(pos,values,regions,valid,category)
  })
  bind_rows(sets)
}

# 2. Start the sums anew in just the neighborhoods from the raw
# H2AK119ub match. A repeated cytosine can support different centers.
one_chromosome <- function(i) {
  chr <- mature_chrom[i]
  regions <- p[p$chrom==chr,]
  data <- readRDS(file.path(mature_sites,paste0("cg_",chr,".rds")))
  chosen <- near_any(data$pos,regions$center)
  location <- data$atlas_index[chosen]
  ix <- findInterval(location,cg$index)
  stopifnot(all(cg$index[ix]==location))
  values <- cg$percent[ix,mature_cells]
  dyads <- paired(data$pos[chosen],data$lab[chosen,,drop=FALSE],values,regions)
  rows <- which(cac$key>=i*step & cac$key<(i+1)*step)
  positions <- cac$key[rows]-i*step
  selected <- rows[near_any(positions,regions$center)]
  lab <- as.matrix(cac[selected,c("ctrl","mut")])
  protected <- paired(cac$key[selected]-i*step,lab,class_cac[selected,],regions)
  cat(chr,nrow(regions),"centers,",sum(chosen),"CGs and",length(selected),"CACs\n")
  list(cg=dyads,cac=protected)
}
result <- parallel::mclapply(seq_along(mature_chrom),one_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(mature_chrom[bad[1]]," ",result[[bad[1]]])
for (context in c("cg","cac")) {
  d <- bind_rows(lapply(result,"[[",context))
  stopifnot(!anyDuplicated(d[c("row","coverage")]))
  print(d %>% group_by(coverage) %>% summarize(eligible=sum(core_n>0 & mid_n>0 & outer_n>0)))
  saveRDS(d,file.path(mature_tables,paste0(context,"_paired_sites.rds")))
}
cat("Saved all 11 pair-specific site profiles in",mature_tables,"\n")
