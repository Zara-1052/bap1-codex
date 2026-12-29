# 87_activity_history/section_87t03_older_extraction.R
# How much did the original one-orientation extraction change the P12 ratio?
# Unit: an mm10 summit in one of eight P12 H3K27ac libraries.
# Inputs: 87t02 proper pairs, 20d counts and the superseded Opus fragments.
# Outputs: tables/half_pairs.rds and half_ratios.tsv. Historical check only.
# Working directory: research/R
# Rscript 87_activity_history/section_87t03_older_extraction.R

source("87_activity_history/history_counts.R")
samples <- read.delim(file.path(history_tables,"libraries.tsv"))
p12 <- subset(samples,mark=="ac" & age=="P12")
proper <- load_history("proper")
sites <- subset(proper,label %in% c("Early","Late","atlas"),select=1:5)
whole <- proper[rownames(sites),p12$sample]
earlier <- file.path(history_work,"retained/opus/fragments_halfpair_superseded")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. The superseded files required read 1 to have positive TLEN. This
# excludes pairs with read 1 on the other side. Use all retained pairs
# for both versions here, with no mapping quality filter or deduplication.
one_orientation <- function(sample) {
  path <- file.path(earlier,paste0(sample,".parquet"))
  pairs <- read_parquet(path,c("ch","left","span"))
  mid <- as.integer(pairs$left)+(as.integer(pairs$span)-1L)%/%2L
  count <- integer(nrow(sites))
  for (k in 1:19) {
    rows <- sites$chrom==paste0("chr",k)
    count[rows] <- summit_count(sort.int(mid[pairs$ch==k],method="radix"),sites$center[rows],500L)
  }
  list(count=count,total=nrow(pairs))
}
old <- parallel::mclapply(p12$sample,one_orientation,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(old,is.list,TRUE)))
half <- as.data.frame(setNames(lapply(old,"[[","count"),p12$sample))
saveRDS(cbind(sites,half),file.path(history_tables,"half_pairs.rds"))

# 2. Sum across both panels for the retained fraction, but use just
# the two Frank classes to compare rank and group separation.
frank <- sites$panel=="frank"
late <- frank & sites$label=="Late"
early <- frank & sites$label=="Early"
separation <- function(n) log2(mean(n[late])/mean(n[early]))
ratios <- data.frame(sample=p12$sample,pairs_half=vapply(old,"[[",0,"total"),
                late_early_log2_full=vapply(whole,separation,0),
                late_early_log2_half=vapply(half,separation,0),
                frac_counted_half=colSums(half)/colSums(whole),
                site_spearman=mapply(function(x,y) cor(x[frank],y[frank],method="spearman"),whole,half))
print(ratios)
write_precise(ratios,file.path(history_tables,"half_ratios.tsv"))
cat("Maximum absolute change in the P12 log2 ratio",
    max(abs(ratios$late_early_log2_full-ratios$late_early_log2_half)),"in",history_tables,"\n")
