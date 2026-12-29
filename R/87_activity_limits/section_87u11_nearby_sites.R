# 87_activity_limits/section_87u11_nearby_sites.R
# Do later and earlier sites still differ inside the same local neighborhoods?
# Unit: an mm10 tile shared by both groups, evaluated in every assay library.
# Inputs: 87t02 counts, 87t06 externally balanced weights and the extended chr8 mask.
# Outputs: tables/geography.tsv, geography_libraries.tsv and tile_weights.rds.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u11_nearby_sites.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/curve_limits.R")
panel <- read_profiles()
x <- panel$sites
m <- panel$libraries
widths <- c(1000000L,250000L,100000L,25000L)

# 1. Begin with fixed group weights and reduce both arms within
# each tile to the smaller of their two masses. A tile with one
# class only cannot contribute. Normalize across surviving tiles.
shared_tiles <- function(positions,w,width,offset) {
  key <- paste(positions$chrom,(positions$center+offset)%/%width)
  g <- match(key,unique(key))
  mass <- rowsum(w,g)
  common <- pmin(mass[,1],mass[,2])
  available <- common[g]>0
  total <- mass[g,,drop=FALSE]
  total[total==0] <- 1
  balanced <- apply(w*common[g]/total,2,scale_group)
  tied <- scale_group(common)
  stopifnot(max(abs(rowsum(balanced,g)-tied))<1e-12,min(1/colSums(balanced^2))>=100)
  list(weights=balanced,group=g,tied=tied,summary=data.frame(
       represented_weight_high=sum(w[available,1]),represented_weight_low=sum(w[available,2]),
       common_weight=sum(common),tiles=sum(common>0)))
}

# 2. For each grid, calculate the group log ratio and its limits.
# Separately form high / (high + low) *inside* each tile. That
# fraction cancels a multiplicative shift specific to a region.
restriction <- estimates <- libraries <- list()
for (target in c("Frank","Zhao")) {
  original <- history_pair(panel$groups,target)
  zone <- rowSums(original)>0 & outside_extended_cre(x)
  sites <- x[zone,]
  w <- apply(original[zone,],2,scale_group)
  for (size in widths) for (shift in c(0L,size%/%2L)) {
    tiles <- shared_tiles(sites,w,size,shift)
    g <- tiles$group
    weights <- tiles$weights
    id <- paste(target,size,shift,sep="_")
    restriction[[id]] <- data.frame(row=which(zone),tile=g,high=weights[,1],
                                    low=weights[,2],common=tiles$tied[g])
    for (stage in ages) for (assay in c("ac","ub")) {
      cohort <- m[m$age==stage & m$mark==assay,]
      n <- fragments(sites,cohort)
      meta <- data.frame(target,age=stage,mark=assay,tile_bp=size,offset=shift,tiles$summary)
      comparison <- measured(n,weights,cohort)
      h <- rowsum(n*weights[,1],g)
      l <- rowsum(n*weights[,2],g)
      valid <- rowSums(h+l<=0)==0 & tiles$tied>0
      tile_weights <- scale_group(tiles$tied[valid])
      fraction <- h[valid,,drop=FALSE]/(h+l)[valid,,drop=FALSE]
      share <- as.vector(tile_weights%*%fraction)
      effect <- contrast(share,cohort)
      estimates[[length(estimates)+1L]] <- data.frame(meta,comparison$summary,
          k_tiles=sum(valid),tile_retention=sum(tiles$tied[valid]),tile_delta_pp=100*effect$delta,
          tile_lo_pp=100*effect$lo,tile_hi_pp=100*effect$hi)
      libraries[[length(libraries)+1L]] <- data.frame(meta[rep(1,nrow(cohort)),],
             cohort[c("sample","genotype","date")],log_ratio=comparison$observed,
             high_fraction=share,row.names=NULL)
    }
  }
}
results <- bind_rows(estimates)
print(filter(results,target=="Zhao",age=="adult",mark=="ac") %>%
  select(tile_bp,offset,tiles,k_tiles,effect,gap_upper,tile_delta_pp,tile_lo_pp,tile_hi_pp))
saveRDS(restriction,file.path(limit_tables,"tile_weights.rds"))
write_precise(results,file.path(limit_tables,"geography.tsv"))
write_precise(bind_rows(libraries),file.path(limit_tables,"geography_libraries.tsv"))
cat(nrow(results),"tile tests in",limit_tables,"\n")
