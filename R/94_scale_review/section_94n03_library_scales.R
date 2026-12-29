# 94_scale_review/section_94n03_library_scales.R
# What total change per genome would make a typical large bin stable?
# Unit    A library measured over eligible autosomal bins with full support.
# Inputs  94n01 bin masks and 94n02 fragment counts for the twelve libraries.
# Outputs 94_scale_review/tables/{background_bins_libraries.tsv,
#         reference_bins.rds,rle_support.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n03_library_scales.R

source("94_scale_review/scale_inputs.R")
metadata <- read_scale("libraries.tsv")
masks <- readRDS(file.path(tables,"bin_eligibility.rds"))
counts <- readRDS(file.path(tables,"fragment_bins.rds"))
example <- "H2AK119ubLateCtrl3"

# 1. Positive support in every library is necessary for a finite
# geometric mean. Use all eligible bins, including zeros, for depth.
# Thus each library has two scaling quantities. The first measures
# recovered fragments. The second estimates a stable typical bin.
background_factor <- function(width) {
  id <- as.character(width)
  index <- which(masks[[id]]$keep)
  x <- counts[[id]][index,,drop=FALSE]
  stopifnot(identical(colnames(x),metadata$public_name))
  depth <- colSums(x)
  positive <- rowSums(x>0)==ncol(x)
  log_count <- log(x[positive,,drop=FALSE])
  log_geometric_mean <- rowMeans(log_count)
  deviation <- log_count-log_geometric_mean
  size_factor <- exp(apply(deviation,2,median))
  # Depth divided by the size factor is proportional to the total
  # implied by the reference. Its additive constant cancels by date.
  total <- log2(depth/size_factor)
  summary <- data.frame(width,library=colnames(x),eligible_bin_reads=depth,
       rle_sf=size_factor,log2_depth_over_sf=total,n_bins=nrow(x),
       n_bins_allpos=sum(positive),metadata[c("public_name","collection_date","genotype")],
       row.names=NULL)
  support <- table(rowSums(x==0))
  list(summary=summary,index=index,positive=positive,log_mean=log_geometric_mean,
       support=data.frame(width,zeros=as.integer(names(support)),bins=as.integer(support)))
}

# 2. Follow the Cre-positive control and the first eligible bins through
# the 15 kb estimate. All twelve libraries contribute to each reference.
first <- background_factor(15000L)
print(first$summary)
i <- head(first$index[first$positive])
d <- counts[["15000"]][i,]
print(data.frame(bin=i,control=d[,example],geo=exp(head(first$log_mean)),
                 log_ratio=log(d[,example])-head(first$log_mean)))
print(first$support)

# 3. The 10 kb estimate uses new support and depth. Keep the
# genomic identities of the included and excluded reference bins.
second <- background_factor(10000L)
results <- list("15000"=first,"10000"=second)
lib <- rbind(first$summary,second$summary)
print(aggregate(log2_depth_over_sf~genotype+width,lib,range))
saveRDS(results,file.path(tables,"reference_bins.rds"))
save_scale(lib,"background_bins_libraries.tsv")
save_scale(rbind(first$support,second$support),"rle_support.tsv")
cat("Saved",nrow(lib),"size factors with genomic support in",tables,"\n")
