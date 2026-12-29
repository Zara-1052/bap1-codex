# 29_k36_context/section_29kc01_level_profiles.R
# Do H3K36me2 and H3K27me3 share positions, or only a genotype contrast?
# Unit    a 4 kb grid window, a 4,001 bp gain-centered window or an internal gene block
# Inputs  29sp04 and 29sp09 normal profiles, 29l0 adult profiles, 29c15 internal block measurements
# Outputs 29_k36_context/tables/ aligned P7 and P21 measurements plus paired level profiles
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc01_level_profiles.R

library(data.table)
setDTthreads(1L)
source("29_visibility/within_levels.R")
out <- "29_k36_context/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
normal_root <- "29_specificity/tables"
summits <- "29_polycomb/tables/rebalance"
d <- readRDS(file.path(summits,"d.rds"))
adult <- readRDS(file.path(summits,"arrays.rds"))
coding <- readRDS("29_coding/tables/profiles_initial_map30.rds")
marks <- c("H3K36me2","H3K27me3")
ages <- c("P7","P21")
ids <- c("landmark","chrom","start","end")
stopifnot(nrow(d)==4752L,!anyDuplicated(d$landmark),identical(d$landmark,adult$landmark))

# 29kc01.1  Align the independent ChIP windows before comparing heights ----
# Each Bap1 gain maps to a single 4 kb grid interval. Its center
# can be displaced by 500 bp from the summit. Retain all five
# input-adjusted marks per age for a later prediction check.
grid <- readRDS(file.path(normal_root,"public_windows.rds"))
public <- as.data.table(tsv_decimal(file.path(normal_root,"laas_all_regions.tsv.gz")))
stopifnot(identical(grid$landmark,public$landmark),identical(grid$part,public$part))
public[,clean:=grid$clean]
gains <- public[startsWith(landmark,"ub_")]
unmapped <- d[!landmark %in% gains$landmark,.(chrom,center,landmark)]
if (nrow(unmapped)) print(head(unmapped))
stopifnot(!anyDuplicated(gains$landmark),!nrow(unmapped))
rounded <- gains[match(d$landmark,landmark)]
quiet <- public[quiet==TRUE]
stopifnot(identical(rounded$chrom,d$chrom),all(rounded$part=="center"),all(rounded$clean),
      max(abs(d$center-rounded$start-2000))<=500L,nrow(quiet)==1477L,!anyDuplicated(quiet$landmark))
print(head(rounded[,..ids][,summit:=d$center]))
print(table(rounded$start+2000L==d$center))
adjusted <- grep("_adj$",names(rounded),value=TRUE)
stopifnot(length(adjusted)==10L)
saveRDS(rounded,file.path(out,"active_reference.rds"))

# 29kc01.2  Measure levels and age-specific ranks in each population ----
# Compute ranks within age. A change in percentile compares
# relative position on each scale. Genotype changes in plotting
# tracks instead use log2(mean signal + 1) within group.
pairs <- list()
point_values <- function(keys,population,measurement,age,x) {
  stopifnot(ncol(x)==2L,nrow(x)==nrow(keys),all(is.finite(x)))
  cbind(keys,k36=x[,1L],k27=x[,2L],population=population,
        measurement=measurement,age=age,n=nrow(keys))
}
midrank <- function(x) (rank(x,ties.method="average")-.5)/length(x)
windows <- list(quiet=quiet,rounded=rounded)
for (population in names(windows)) {
  z <- windows[[population]]
  positions <- z[,..ids]
  stopifnot(all(z$end-z$start==4000L),uniqueN(z$chrom)==19L)
  panel <- function(age,type) as.matrix(z[,paste(age,marks,type,sep="_"),with=FALSE])
  for (age in ages) {
    check <- log2((panel(age,"IP")+.25)/(panel(age,"input")+.25))
    stopifnot(max(abs(check-panel(age,"adj")))<1e-9)
  }
  for (measure in c("IP","adj")) {
    ranks <- list()
    for (age in ages) {
      v <- panel(age,measure)
      pairs[[length(pairs)+1L]] <- point_values(positions,population,measure,age,v)
      ranks[[age]] <- apply(v,2L,midrank)
    }
    difference <- ranks$P21-ranks$P7
    pairs[[length(pairs)+1L]] <- point_values(positions,population,measure,"P21_minus_P7_rank",difference)
  }
  for (genotype in c("ctrl","mut"))
    pairs[[length(pairs)+1L]] <- point_values(positions,population,"plot_mean",genotype,panel(genotype,"CUT"))
  difference <- historical_log(panel("mut","CUT")+1)-historical_log(panel("ctrl","CUT")+1)
  pairs[[length(pairs)+1L]] <- point_values(positions,population,"plot_mean","mut_minus_ctrl",difference)
}

# 29kc01.3  Use each adult library at exact summit positions ----
# Here average library logs within genotype. The six K36 pairs
# are accompanied by four H3K27me3 pairs. The latter use mapped
# fragment CPM with offset 0.25. Keep half-open coordinates.
flatten <- function(x) cbind(x[,1L,],x[,2L,])
k36 <- condition_levels(flatten(adult$k))
k27 <- condition_levels(flatten(adult$adult_log))
positions <- d[,.(landmark,chrom,center,start=center-2000L,end=center+2001L)]
for (label in colnames(k36)) {
  v <- cbind(k36[,label],k27[,label])
  pairs[[length(pairs)+1L]] <- point_values(positions,"exact","six_pairs",label,v)
}

# 29kc01.4  Test position differences after subtracting the gene mean ----
# Internal blocks must have at least one other retained internal
# block in the same expressed gene. H3K27me3 now uses 0.025 per
# kb per million. Center each condition before subtraction.
blocks <- copy(coding$blocks)
blocks[,interiors:=sum(internal),by=id]
use <- which(blocks$expressed & blocks$internal & blocks$interiors>=2L)
positions <- blocks[use,.(id,block,chrom,start,end,bp)]
stopifnot(nrow(positions)==11509L,uniqueN(positions$id)==1451L)
k36 <- condition_levels(coding$logs$k36[use,],positions$id)
k27 <- condition_levels(historical_log(coding$signal$adult[use,]+.025),positions$id)
print(head(cbind(positions,k36_ctrl=k36[,1L],k27_ctrl=k27[,1L])))
for (label in colnames(k36)) {
  v <- cbind(k36[,label],k27[,label])
  pairs[[length(pairs)+1L]] <- point_values(positions,"gene_interior","six_pairs_centered",label,v)
}
profiles <- rbindlist(pairs,fill=TRUE)
print(profiles[,.(rows=.N),by=.(population,measurement)])
saveRDS(profiles,file.path(out,"level_profiles.rds"))
cat("Saved both data sets in",out,"\n")
