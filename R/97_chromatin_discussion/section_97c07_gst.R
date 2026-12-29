# 97_chromatin_discussion/section_97c07_gst.R
# Can an excess of GST peak gains coexist with a lower median across genes?
# Unit    One fixed adult peak window or one autosomal gene body.
# Inputs  65_gst_scale/tables/models and gene_ratios.rds from 65gs08 and 65gs11b.
# Outputs 97_chromatin_discussion/tables/gst_{windows,bodies,medians}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c07_gst.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

gst <- "65_gst_scale/tables"
historical <- c("diffbind_full","share_q30u","aut_q15","background","percentile","rle_peaks")
revised <- c("outside","percentile_full")
fdr <- 0.05

# 1. On the 14 libraries in July and September, ask how many fixed
# windows show higher GST in mutant than control at FDR below 5%.
# 65gs08 flags missing adjusted values and stores them as 1.
first <- readRDS(file.path(gst,"models/fall2025__diffbind_full__cond.rds"))
windows <- first$table
stopifnot(!anyDuplicated(windows$peak_id),all(windows$padj[windows$missing_q]==1))
gain <- subset(windows,padj<fdr & log2FC>0)
loss <- subset(windows,padj<fdr & log2FC<0)
print(first$design)
print(head(gain))
cat(sprintf("Full library sizes, %d higher and %d lower of %d windows\n",
            nrow(gain),nrow(loss),nrow(windows)))

# Keep the condition-only design and the same windows for all six
# original exposures. 65gs08b also tests deduplicating background
# inserts and carrying additional precision in the percentile factor.
count_calls <- function(scale) {
  fit <- readRDS(file.path(gst,"models",paste0("fall2025__",scale,"__cond.rds")))
  a <- fit$table
  stopifnot(identical(fit$design,first$design),identical(windows$peak_id,a$peak_id),
            all(a$padj[a$missing_q]==1))
  data.frame(scale=scale,original=scale %in% historical,n_windows=nrow(a),
     ctrl=sum(fit$design[,"Conditionmut"]==0),mut=sum(fit$design[,"Conditionmut"]==1),
     missing_q=sum(a$missing_q),up=sum(a$padj<fdr & a$log2FC>0,na.rm=TRUE),
     down=sum(a$padj<fdr & a$log2FC<0,na.rm=TRUE),
     median_log2FC=median(a$log2FC,na.rm=TRUE))
}
balance <- bind_rows(lapply(c(historical,revised),count_calls)) %>%
    mutate(gains_per_loss=up/down,more_gains=up>down)
print(balance)
write_precise(balance,file.path(out,"gst_windows.tsv"))

# 2. Each gene now has one log2 ratio of genotype means. A gene
# can carry several peaks or none. Counting peaks near a gene would
# give their assigned peak fold, a different measure (65gs16).
x <- readRDS(file.path(gst,"gene_ratios.rds"))
pools <- c("8v8_all_adult","7v7_diffbind14","260404","250724","250917","MeCP2Ctrl/Mut.bw")
scales <- c("rnorm","norm","share","pooled_bigwig")
grid <- expand.grid(endpoint=c("original","restored"),kind=scales,pool=pools,stringsAsFactors=FALSE)
grid <- subset(grid,(kind=="pooled_bigwig")== (pool=="MeCP2Ctrl/Mut.bw"))
grid$key <- with(grid,paste(endpoint,kind,pool,sep="__"))
stopifnot(!anyDuplicated(x$gene),all(grid$key %in% names(x$measurements)))
gene_id <- match("Tmeff2",x$gene)
print(cbind(grid[,1:3],Tmeff2_log2=vapply(x$measurements[grid$key],function(z) z[gene_id],0.0)))
gene_summary <- function(z) {
  eligible <- is.finite(z)
  data.frame(n_genes=sum(eligible),excluded=sum(!eligible),median=median(z[eligible]),
             frac_negative=mean(z[eligible]<0))
}
bodies <- cbind(grid[1:3],bind_rows(lapply(x$measurements[grid$key],gene_summary)))
rownames(bodies) <- NULL
print(subset(bodies,endpoint=="original"))
write_precise(bodies,file.path(out,"gst_bodies.tsv"))

# 3. Compare medians holding one choice fixed. 'rnorm' is the
# percentile-adjusted track. 'norm' is RPKM. 'share' divides
# midpoint counts by the library's usable fragment count. Omitting
# the April 2026 pair changes the sample set, even at fixed scale.
differences <- function(endpoint_id) {
  z <- subset(bodies,endpoint==endpoint_id)
  pooled <- z$median[z$kind=="pooled_bigwig"]
  m <- z$median[z$kind=="rnorm" & z$pool=="8v8_all_adult"]
  n <- z$median[z$kind=="rnorm" & z$pool=="7v7_diffbind14"]
  z %>% filter(kind %in% c("share","norm"),pool %in% pools[1:2]) %>%
    mutate(pooled_bigwig=pooled,rnorm_all=m,pool_change=ifelse(pool==pools[1],0,n-m),
           scale_change=median-(rnorm_all+pool_change),total_change=median-pooled_bigwig)
}
paths <- bind_rows(lapply(unique(grid$endpoint),differences))
print(paths)
write_precise(paths,file.path(out,"gst_medians.tsv"))
cat("Saved GST counts and gene medians in",out,"\n")
