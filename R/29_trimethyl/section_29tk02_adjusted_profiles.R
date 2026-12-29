# 29_trimethyl/section_29tk02_adjusted_profiles.R
# Could apparent H3K36me3 information reflect H3K27me3 signal in that assay?
# Unit    one of twelve signed library scores per coding gene or block
# Inputs  29tk01 site-aligned tracks, 29sp05 measured component estimates
# Outputs 29_trimethyl/tables/ signed signal matrices and per-site control means, changes and negative counts
# From research/R in mariner_env run
# Rscript 29_trimethyl/section_29tk02_adjusted_profiles.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_measurements.R")
out <- "29_trimethyl/tables"
source <- "29_specificity/tables/specificity_empirical.tsv"
calibration <- as.data.table(tsv_decimal(source))[mark=="k36me3"]
labels <- c("intact","A","B")

# 29tk02.1  Keep the original and both assay sensitivities separate ----
# The subtraction uses 30% of a scaled H3K27me3 proxy. A and
# B use disjoint pairs of libraries within each genotype.
# Keep negative corrected values, applying the log to the
# absolute value before restoring the sign.
for (name in c("genes","blocks")) {
  file <- file.path(out,paste0("tri_positions_",name,".tsv.gz"))
  d <- as.data.table(tsv_decimal(file))
  k36 <- grep("^adult_k36me3",names(d),value=TRUE)
  k27 <- grep("^adult_me3",names(d),value=TRUE)
  raw <- as.matrix(d[,..k36])
  proxy <- as.matrix(d[,..k27])
  stopifnot(length(k36)==12L,length(k27)==8L)
  keys <- intersect(c("id","chrom","block","bp","retained_bp","ever"),names(d))
  features <- d[,..keys]
  matrices <- list()
  for (label in labels) {
    x <- raw
    if (label!="intact") {
      j <- match(label,c("A","B"))-1L
      selected <- calibration[half==j][match(k36,track)]
      stopifnot(identical(selected$track,k36),min(selected$upper)>0)
      for (group in 0:1) {
        i <- 6L*group+1:6
        area <- rowMeans(proxy[,4L*group+2L*j+1:2])
        x[,i] <- raw[,i]-.30*outer(area,selected$upper[i])
      }
    }
    z <- sign(x)*historical_log(1+abs(x))
    stopifnot(all(is.finite(z)))
    matrices[[label]] <- z
    features[,(paste0("tri_base_",label)):=rowMeans(z[,1:6])]
    features[,(paste0("tri_change_",label)):=rowMeans(z[,7:12]-z[,1:6])]
    features[,(paste0("tri_negative_",label)):=rowSums(z<0)]
    cat(name,label,sum(z<0),"negative measurements of",length(z),"\n")
  }
  print(head(features[,.(id,tri_change_intact,tri_change_A,tri_change_B)]))
  saveRDS(list(features=features,values=matrices),file.path(out,paste0(name,"_profiles.rds")))
  write_precise(features,file.path(out,paste0(name,"_proxy.tsv.gz")))
}
cat("Saved signed proxy profiles in",out,"\n")
