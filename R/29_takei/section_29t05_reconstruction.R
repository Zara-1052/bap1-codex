# 29_takei/section_29t05_reconstruction.R
# Are the same spots used in the published median and fraction maps?
# Unit is a 200 kb region within one published cell population.
# Inputs are the deposited ensembles in 29t02 and the three recalculated
# all-spot profiles in 29t04. Outputs are three reconstruction tables and
# tables/repeatability.tsv with both animals kept separate.
# Working directory is research/R
# Rscript 29_takei/section_29t05_reconstruction.R

library(data.table)
setDTthreads(2L)
source("29_takei/spatial_inputs.R")
out <- "29_takei/tables"
published <- readRDS(file.path(out,"median.rds"))
fraction <- readRDS(file.path(out,"fraction.rds"))
profiles <- lapply(profile_names,function(s) readRDS(file.path(out,paste0(s,".rds"))))
pooled <- profiles[[1L]]
one <- profiles[[2L]]
two <- profiles[[3L]]
for (table in c(profiles,list(fraction))) {
  stopifnot(identical(table$bin_id,published$bin_id),identical(table$cell_type,published$cell_type))
}

# 29t05.1  Compare total spots before choosing a marker threshold ----
# A median can match a public profile even when the published edge
# fraction uses a smaller population of spots. Read this count check first.
comparison <- data.table(cell=pooled$cell_type,bin_id=pooled$bin_id,
                         reported=published$edge_total,reproduced=pooled$spots)
counts <- comparison[,.(n_bins=.N,reported=sum(reported),reproduced=sum(reproduced),
                    discrepancies=sum(reported!=reproduced),max_abs=max(abs(reported-reproduced))),by=cell]
print(counts)
write_precise(counts,file.path(out,"reconstruction_counts.tsv"))

# 29t05.2  Try both treatments of spots tied exactly at the threshold ----
# Intensities are called high above 1.5. Edge distance in micrometres
# has the opposite direction, with a spot near the edge called below
# the distance threshold. Compare both to the deposited fractions.
marker_checks <- edge_checks <- list()
for (cell in unname(ensemble)) {
  i <- which(pooled$cell_type==cell)
  marker_checks[[cell]] <- rbindlist(lapply(channels,function(k) {
    keep <- i[is.finite(pooled[[k]][i]) & is.finite(published[[k]][i])]
    a <- pooled[[k]][keep]
    b <- published[[k]][keep]
    distance <- abs(a-b)
    above <- pooled[[paste0("above__",k)]][i]
    ties <- pooled[[paste0("ties__",k)]][i]
    seen <- pooled[[paste0("n__",k)]][i]
    inclusive <- above+proportion(ties,seen)
    err <- abs(fraction[[k]][i]-above)
    err_inclusive <- abs(fraction[[k]][i]-inclusive)
    data.table(cell=cell,marker=k,n=length(i),nonnull=length(keep),rho=cor(a,b,method="spearman"),
               max_abs=max(distance),within_micro=sum(distance<1e-6),max_frac_abs=max(err,na.rm=TRUE),
               frac_strict=sum(err<1e-8,na.rm=TRUE),frac_inclusive=sum(err_inclusive<1e-8,na.rm=TRUE),
               ties=sum(ties))
  }))
  edge_checks[[cell]] <- rbindlist(lapply(distances,function(distance) {
    below <- pooled[[paste0("under_",distance)]][i]
    ties <- pooled[[paste0("equal_",distance)]][i]
    f <- published[[paste0("edge_frac_",distance)]][i]
    err <- abs(f-proportion(below,pooled$spots[i]))
    err_inclusive <- abs(f-proportion(below+ties,pooled$spots[i]))
    data.table(cell=cell,distance=distance,n=length(i),strict=sum(err<1e-8,na.rm=TRUE),
               inclusive=sum(err_inclusive<1e-8,na.rm=TRUE),ties=sum(ties),max_abs=max(err,na.rm=TRUE))
  }))
}
print(marker_checks$Granule[marker %in% c("H3K27me2","H3K27me3","n_per_dist(um)")])
print(edge_checks$Granule)
write_precise(rbindlist(marker_checks),file.path(out,"reconstruction_median.tsv"))
write_precise(rbindlist(edge_checks),file.path(out,"reconstruction_edge.tsv"))

# 29t05.3  Check whether the two image replicates rank regions similarly ----
# Require all eight original probe slots in an autosomal interval. Count
# the observed spots separately for each animal. Tied values share ranks.
measures <- c(channels,paste0("above__",markers),"tri_di_only","tri_both",
              "cell_tri_di_only","cell_tri_both")
repeatability <- list()
for (cell in unname(ensemble)) {
  eligible <- pooled$cell_type==cell & pooled$autosome & pooled$complete
  for (minimum in c(1L,30L)) {
    covered <- eligible & one$spots>=minimum & two$spots>=minimum
    result <- rbindlist(lapply(measures,function(k) {
      keep <- covered & is.finite(one[[k]]) & is.finite(two[[k]])
      x <- one[[k]][keep]
      y <- two[[k]][keep]
      estimable <- length(x)>=10L && uniqueN(x)>1L && uniqueN(y)>1L
      data.table(cell=cell,marker=k,min_spots=minimum,n=length(x),
                 rho=if (estimable) cor(x,y,method="spearman") else NA_real_,
                 r=if (estimable) cor(x,y) else NA_real_)
    }))
    repeatability[[paste(cell,minimum)]] <- result
  }
}
repeatability <- rbindlist(repeatability)
print(repeatability[cell=="Granule" & min_spots==30L & marker %in% primary_channels])
write_precise(repeatability,file.path(out,"repeatability.tsv"))
cat("Saved reconstruction and replicate comparisons in",out,"\n")

