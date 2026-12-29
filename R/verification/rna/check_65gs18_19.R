# From research/R   Rscript verification/rna/check_65gs18_19.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
arrays <- list()
d <- read_scale("scale_window_plot.tsv")
for (name in unique(d$scale)) {
  fit <- read_scale(paste0("models/fall2025__",name,"__cond.rds"))$table
  keep <- !fit$missing_q & fit$padj<.05
  observed <- d$signed[d$scale==name]
  expected <- c(sum(keep & fit$log2FC>0),-sum(keep & fit$log2FC<0))
  arrays[[name]] <- part4(paste("windows",name),observed,expected)
}
peaks <- read_scale("scale_gene_plot.tsv")
measurement <- read_scale("native_gene_means.rds")$bins_restored
gene <- read_scale("scale_genes.tsv")
adult <- subset(read_gst("library_size.tsv"),stage=="adult")
for (i in seq_len(nrow(peaks))) {
  sample <- adult[adult$batch!=260404 | peaks$pool[i]=="8v8_all_adult",]
  if (peaks$kind[i]=="share") {
    x <- gst_counts("genes","restored")[gene$source_order,sample$track]
    y <- sweep(x,2,sample$frag_q30u,"/")
  } else y <- measurement[,paste0(sample$track,"__",peaks$kind[i])]
  mut <- rowMeans(y[,sample$genotype=="mut"])
  ctrl <- rowMeans(y[,sample$genotype=="ctrl"])
  use <- ctrl>0 & mut>0
  expected <- c(sum(use),median(log2(mut[use])-log2(ctrl[use])),mean(mut[use]<ctrl[use]))
  id <- paste(peaks$pool[i],peaks$kind[i])
  arrays[[id]] <- part4(id,as.numeric(peaks[i,c("n_genes","median","frac_negative")]),expected,1e-12)
}
frac <- read_scale("age_fraction_contrast.tsv")
original <- frac[frac$assignment=="original",]
arrays$frip <- part4("printed age effect",round(c(original$ctrl_log2,original$mut_log2,original$difference_log2),3),
                     c(.273,.474,.201))
arrays$call <- part4("reported adult-higher calls",c(original$reported_adult_higher_ctrl,original$reported_adult_higher_mut),
                     c(10930,23117))
y <- read_gst("p12_pc_splits.tsv",young_tables)
arrays$split <- part4("P12 PC1 splits",as.numeric(tapply(y$in_tail,y$set,sum)),c(2,2))
corrected <- read_gst("enrichment_correction.tsv",young_tables)
mask <- read_gst("mask_totals.tsv",young_tables)
expected <- corrected$enrichment*(mask$nonN[1]/mask$bp[1])*(corrected$bp/corrected$nonN)
arrays$bounds <- part4("three visible-base correction factors",corrected$corrected,expected,1e-12)
b <- read_gst("corrected_bounds.tsv",young_tables)
numerator <- b$visible*2^b$observed_log2-1
check <- rep(NA_real_,length(numerator))
ok <- b$visible>1 & numerator>0
check[ok] <- log2(numerator[ok]/(b$visible[ok]-1))
check[b$visible>1 & numerator<=0] <- -Inf
stopifnot(identical(is.infinite(check),is.infinite(b$corrected_log2)))
arrays$effects <- part4("all published fragment interval endpoints",b$corrected_log2,check,1e-12)
z <- read_gst("measured_ratios.tsv",young_tables)
arrays$upper <- part4("P13 upper to September adult",round(z$ratio[z$adult=="a250917"],2),c(.10,.13,.19))
finish_arrays(arrays,"s18_19")
