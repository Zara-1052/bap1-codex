# 29_contacts/section_29n03_weighted_neighbors.R
# Can the measured Hi-C preference add information beyond an ordinary linear neighborhood?
# Unit    one focal 25 kb bin and one interval of equidistant partner lags
# Inputs  29n01 regional marks and 29n02 left-versus-right preferences
# Outputs 29_contacts/tables/ neighbor_features.rds and direct weighted comparisons
# Working directory research/R
# Rscript 29_contacts/section_29n03_weighted_neighbors.R

library(data.table)
setDTthreads(1L)
source("29_contacts/neighbor_measures.R")
probes <- fread(file.path(neighbor_directory,"neighbor_probes.tsv"))
controls <- c("observed","displace","remote")

# 29n03.1  Separate the unweighted mean from its directional correction ----
# Let L and R denote partner signals, and p the signed rightward
# preference. The contact-weighted mean is (R+L)/2 + p × (R−L)/2.
# The zero placeholders for an entirely unavailable band are paired
# with N=0. These rows cannot enter the predictive model.
band_features <- function(choice,partners,lags,label) {
  j <- match(lags,distance_bins)
  visible <- choice$usable[,j,drop=FALSE]
  n <- rowSums(visible)
  denominator <- pmax(1L,n)
  score <- choice$observed[,j,drop=FALSE]
  columns <- list()
  columns[[paste0("N",label)]] <- as.integer(n)
  columns[[paste0("heterogeneity",label)]] <- rowSums(visible*score^2)/denominator
  for (mark in names(partners)) {
    left <- partners[[mark]]$left[,j,drop=FALSE]
    right <- partners[[mark]]$right[,j,drop=FALSE]
    linear <- ifelse(visible,(right+left)/2,0)
    half_difference <- ifelse(visible,(right-left)/2,0)
    columns[[paste("linear",mark,label,sep="_")]] <- rowSums(linear)/denominator
    for (name in controls) {
      weight <- choice[[name]][,j,drop=FALSE]
      columns[[paste(name,mark,label,sep="_")]] <- rowSums(half_difference*weight)/denominator
    }
  }
  as.data.table(columns)
}
sites <- focal[chrom=="chr1"]
example <- directions[["chr1 P13_ice_ctrl"]]
neighbors <- neighbor_values("chr1",sites$bin)
small <- band_features(example,neighbors,distance_sets[["2_4"]],"2_4")
print(head(small[,.(N2_4,linear_A0_diff_2_4,observed_A0_diff_2_4,remote_A0_diff_2_4)]))

# 29n03.2  Keep all age, normalization, side and distance alternatives ----
# The same focal membership is used for every map. Each model will
# still have to pass all five map-specific coverage checks.
measurements <- list()
for (chr in grid$chrom) {
  d <- focal[chrom==chr]
  neighbors <- neighbor_values(chr,d$bin)
  for (method_id in sources$method) {
    name <- paste(chr,method_id)
    choice <- directions[[name]]
    stopifnot(identical(d$landmark,choice$landmark))
    values <- lapply(names(distance_sets),function(label)
                 band_features(choice,neighbors,distance_sets[[label]],label))
    measurements[[name]] <- cbind(d[,.(landmark,chrom)],method=method_id,do.call(cbind,values))
  }
}
features <- rbindlist(measurements)
stopifnot(!anyDuplicated(features,by=c("landmark","method")))
print(features[,.(n=.N,no_nearby_pairs=sum(N2_4==0),no_far_pairs=sum(N41_80==0)),by=method])

# 29n03.3  Confirm that the two terms recover the direct weighted mean ----
# The direct check in 29n02 always uses the first regional library
# half. Include every age, map, genotype and complete distance band.
probes[,decomposed:=NA_real_]
for (label in names(distance_sets)) {
  x <- probes[band==label]
  values <- features[x,on=.(chrom,method,landmark)]
  direct <- values[[paste0("linear_A0_diff_",label)]]+values[[paste0("observed_A0_diff_",label)]]
  probes[band==label,decomposed:=direct]
}
probes[,difference:=decomposed-directly_weighted]
stopifnot(max(abs(probes$difference))<=1e-9)
write_precise(probes,file.path(neighbor_directory,"neighbor_weight_checks.tsv"))
saveRDS(features,file.path(neighbor_directory,"neighbor_features.rds"))
cat("Saved",nrow(features),"rows of neighborhood measurements in",neighbor_directory,"\n")
