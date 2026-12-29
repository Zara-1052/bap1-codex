# 65_gst_scale/section_65gs11a_pooled_tracks.R
# Did the pooled adult tracks also contain the April adult pair?
# Unit    A nonzero chromosome 19 bin or a gene with positive pooled and predicted signal.
# Inputs  65gs01 chromosome grids and 65gs09a exact-width gene means.
# Outputs 65_gst_scale/tables/ pooled_by_bin.tsv, pooled_by_gene.tsv, pooled_gene_check.tsv.gz,
#         and pool_examples.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs11a_pooled_tracks.R

source("65_gst_scale/signal_grid.R")
adult <- subset(gst_libraries(),stage=="adult")
means <- read_scale("native_gene_means.rds")$native
predictions <- list()
chrom <- "chr19"
pool_file <- c(ctrl="pooled_MeCP2Ctrl",mut="pooled_MeCP2Mut")

# 1. Candidate means assign each library equal weight. Keep
# either member's nonzero bins. The fitted line passes through zero.
bins_report <- genes_report <- samples <- list()
for (g in c("ctrl","mut")) {
  lib <- adult[adult$genotype==g,]
  name <- pool_file[[g]]
  y <- track_values(name,chrom)
  groups <- list("250917"=lib$batch=="250917",fall2025=lib$batch!="260404",
                 adult_all=rep(TRUE,nrow(lib)))
  for (kind in c("rnorm","norm")) {
    x <- vapply(lib$track,track_values,numeric(length(y)),chr=chrom,kind=kind)
    for (label in names(groups)) {
      i <- groups[[label]]
      observed <- rowMeans(x[,i,drop=FALSE])
      keep <- y>0 | observed>0
      slope <- sum(observed[keep]*y[keep])/sum(observed[keep]^2)
      residual <- y[keep]-slope*observed[keep]
      key <- paste(g,kind,label)
      bins_report[[key]] <- data.frame(pooled=name,candidate=paste("mean",kind,label,sep="_"),
          n_tracks=sum(i),n_bins=sum(keep),slope,r=cor(observed[keep],y[keep]),
          rel_rmse=sqrt(mean(residual^2))/mean(y[keep]),max_abs_resid=max(abs(residual)))
      sample <- which(keep)[which.max(abs(residual))]
      samples[[key]] <- data.frame(pooled=name,kind,label,chrom,start0=(sample-1L)*50L,
               reported=y[sample],predicted=observed[sample],predicted_with_slope=slope*observed[sample])
    }
  }

  # 2. At whole genes the independent check instead requires both
  # values positive. Test the 8-library, 7-library and RPKM means.
  candidates <- list(mean_rnorm_8_with_260404=paste0(lib$track,"__rnorm"),
     mean_rnorm_7_without_260404=paste0(lib$track[groups$fall2025],"__rnorm"),
     mean_norm_8_with_260404=paste0(lib$track,"__norm"))
  y <- means[,name]
  for (label in names(candidates)) {
    x <- rowMeans(means[,candidates[[label]]])
    keep <- x>0 & y>0
    relative <- abs(y[keep]-x[keep])/y[keep]
    predictions[[paste(g,label)]] <- data.frame(gene=rownames(means),pooled=g,model=label,
                                                 reported=y,predicted=x,keep)
    genes_report[[paste(g,label)]] <- data.frame(pooled=paste0("pooled_",g),candidate=label,
        n_genes=sum(keep),slope=sum(x[keep]*y[keep])/sum(x[keep]^2),
        max_rel_diff=max(relative),median_rel_diff=median(relative))
  }
}
results <- do.call(rbind,bins_report)
reports <- do.call(rbind,genes_report)
print(results,row.names=FALSE)
print(reports,row.names=FALSE)
write_precise(results,file.path(scale_tables,"pooled_by_bin.tsv"))
write_precise(reports,file.path(scale_tables,"pooled_by_gene.tsv"))
write_precise(do.call(rbind,samples),file.path(scale_tables,"pool_examples.tsv"))
write_precise(do.call(rbind,predictions),file.path(scale_tables,"pooled_gene_check.tsv.gz"))
cat("Saved individual pool checks and residuals in",scale_tables,"\n")
