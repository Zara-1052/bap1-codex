# 29_takei/section_29t02_published_profiles.R
# Do the deposited medians and fractions refer to the same regions?
# Unit is a 200 kb label and a published cell type in normal adult tissue.
# Inputs are the Takei median, fraction and edge CSVs and 29t01 bin labels.
# Outputs are tables/median.rds, fraction.rds, marker_summary.tsv and unmatched keys.
# Working directory is research/R
# Rscript 29_takei/section_29t02_published_profiles.R

library(data.table)
setDTthreads(2L)
source("29_takei/spatial_inputs.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
out <- "29_takei/tables"
bins <- readRDS(file.path(out,"bins.rds"))
selected <- readRDS(file.path(out,"selected_markers.rds"))
key <- "200kb name"

# 29t02.1  Align one population without losing the extra labels ----
# The fraction file uses a different order. Keep the fraction-only
# regions in a separate table, and use the original bin IDs for matching.
granule <- takei_csv(file.path(study,"leiden_0+1.csv"))
above <- takei_csv(file.path(study,"granule.csv"))
unmatched <- above[!above[[key]] %in% granule[[key]],..key]
print(head(unmatched))
stopifnot(!anyDuplicated(above[[key]]),!anyDuplicated(granule[[key]]))
print(granule[1:4,c(key,"H3K27me2") ,with=FALSE])
print(above[match(granule[[key]][1:4],above[[key]]),c(key,"H3K27me2"),with=FALSE])

# 29t02.2  Read each antibody and nuclear distance on that grid ----
# Edge fractions should agree with integer hits divided by total_counts.
# Later compare these denominators with the spots used for the medians.
medians <- fractions <- summaries <- extras <- list()
for (cluster in names(ensemble)) {
  cell <- ensemble[[cluster]]
  z <- takei_csv(file.path(study,paste0("leiden_",cluster,".csv")))
  b <- takei_csv(file.path(study,paste0(tolower(cell),".csv")))
  edge <- takei_csv(file.path(study,paste0("edge_",tolower(cell),".csv")))
  stopifnot(identical(z[[key]],bins$bin_id),all(z$start==bins$source_start),
            identical(z[[key]],edge[[key]]),all(edge$start==z$start),all(edge$chrom==bins$chrom),
            !anyDuplicated(b[[key]]),all(z[[key]] %in% b[[key]]))
  extras[[cell]] <- b[!b[[key]] %in% z[[key]],.(bin_id=get(key),cell_type=cell)]
  b <- b[match(z[[key]],b[[key]])]
  measures <- setdiff(names(b),key)
  stopifnot(setequal(measures,setdiff(names(z),c(key,"start","trans_score"))),
            all(selected %in% measures),all(is.finite(as.matrix(z[,..measures]))),
            all(is.finite(as.matrix(b[,..measures]))),min(b[,..measures])>=0,max(b[,..measures])<=1,
            all(between(z$n_rad_score,0,1)),all(z[["n_per_dist(um)"]]>=0),all(edge$total_counts>0))
  prefix <- bins[,.(bin_id,chrom,start,end,n_loci,complete,autosome)]
  prefix[,cell_type:=cell]
  set(prefix,j="cluster",value=cluster)
  observed <- cbind(prefix,z[,c(measures,"trans_score"),with=FALSE])
  observed[,edge_total:=edge$total_counts]
  previous <- 0
  for (distance in distances) {
    fraction <- edge[[paste0("frac_",distance)]]
    calculated <- edge[[paste0("larger_then_",distance)]]/edge$total_counts
    stopifnot(all(between(fraction,0,1)),all(abs(fraction-calculated)<1e-12),all(fraction>=previous-1e-12))
    observed[,(paste0("edge_frac_",distance)):=fraction]
    previous <- fraction
  }
  medians[[cell]] <- observed
  fractions[[cell]] <- cbind(prefix,b[,..measures])

  # A fraction times the edge count is an independent check of its
  # denominator. It does not identify which spots were eligible.
  summaries[[cell]] <- rbindlist(lapply(measures,function(k) {
    x <- z[[k]]
    y <- b[[k]]
    expected <- y*edge$total_counts
    data.table(cell_type=cell,marker=k,notebook=k %in% selected,n=nrow(z),
      n_fraction_only=nrow(extras[[cell]]),median_z=median(x),iqr=IQR(x),
      median_fraction=median(y),n_consistent_denominator=sum(abs(expected-round(expected))<=1e-6),
      rho=if (uniqueN(x)>1L && uniqueN(y)>1L) cor(x,y,method="spearman") else NA_real_)
  }))
  cat(cell,nrow(z),"regions,",nrow(extras[[cell]]),"fraction-only,",
      sum(edge$total_counts),"reported edge spots,",sum(is.na(z$trans_score)),"missing trans scores\n")
}
published <- rbindlist(medians)
thresholded <- rbindlist(fractions)
stopifnot(!anyDuplicated(published,by=c("cell_type","bin_id")),
          identical(published$bin_id,thresholded$bin_id),identical(published$cell_type,thresholded$cell_type))
saveRDS(published,file.path(out,"median.rds"))
saveRDS(thresholded,file.path(out,"fraction.rds"))
write_precise(rbindlist(summaries),file.path(out,"marker_summary.tsv"))
write_precise(rbindlist(extras),file.path(out,"fraction_only.tsv"))
cat("Saved",nrow(published),"cell-by-region observations in",out,"\n")

