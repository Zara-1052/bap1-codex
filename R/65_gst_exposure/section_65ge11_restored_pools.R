# 65_gst_exposure/section_65ge11_restored_pools.R
# Does the excess in 5mCG recur in each sex and batch?
# Unit    Four mutant-versus-control comparisons on the same local genes.
# Inputs  07c restored counts and 65ge09 endpoint-matched genes.
# Outputs 65_gst_exposure/tables/{gst_pools.tsv,restored_pairs.tsv,
#         pool_changes.tsv,restored_pool_fit.rds}.
# From research/R run
# Rscript 65_gst_exposure/section_65ge11_restored_pools.R

source("65_gst_exposure/local_inputs.R")
source("65_gst_exposure/local_effects.R")
genes <- read_local("gst_genes.tsv.gz")
counts <- new_genes()
samples <- adult_pools()
old <- read_local("eligibility_pools.tsv")
marks <- c("mc","hmc","modc")
key_strings <- function(chrom,left,right,gene) paste(chrom,left,right,gene,sep="@")

# 1. Use both ends of the restored locus. A chromosome, start and
# symbol alone cannot distinguish every interval in the count table.
i <- match(with(genes,key_strings(chrom,start,end,gene)),
           with(counts,key_strings(chrom,zero_based_start,exclusive_end,name)))
stopifnot(!anyNA(i),!anyDuplicated(i),all(genes$corrected_sites==counts$corrected_sites[i]))
data <- cbind(genes,counts[i,startsWith(names(counts),"evoC-"),drop=FALSE])
x <- data$gain_local_new
values <- pool_percentages(data,"mc",samples)
print(head(data.frame(data[region_key],values),3))
excess <- colMeans(values[x,])-colMeans(values[!x,])
print(data.frame(samples,excess))

# 2. Subtract those within-pool differences across each genotype pair.
# Keep one contribution per matched sex and batch. A change in this
# contrast is a difference of percentage points between groups.
labels <- paste0(substr(toupper(samples$sex[1:4]),1,1),samples$batch[1:4])
stopifnot(identical(labels,c("F1","F2","M1","M2")),
          identical(samples$sex[1:4],samples$sex[5:8]),identical(samples$batch[1:4],samples$batch[5:8]))
fits <- setNames(lapply(marks,function(mark) compare_pools(data,mark,"gain_local_new",samples)),marks)
summaries <- lapply(marks,function(mark) {
  fit <- fits[[mark]]
  v <- fit$design$change[5:8]-fit$design$change[1:4]
  gap <- qt(.975,3)*sd(v)/2
  stopifnot(abs(mean(v)-fit$effect$gap)<1e-12,abs(mean(v)-gap-fit$effect$lo)<1e-12)
  data.frame(mark,mean=mean(v),low=mean(v)-gap,high=mean(v)+gap,as.data.frame(t(setNames(v,labels))))
})
records <- do.call(rbind,summaries)
print(records)
write_precise(records,file.path(local_tables,"gst_pools.tsv"))
saveRDS(fits,file.path(local_tables,"restored_pool_fit.rds"))

# 3. Show the old and new contrasts on the same pair. The residual
# after subtracting both classified components from total modification
# measures the small contribution of untyped modified calls.
pairs <- do.call(rbind,lapply(fits,"[[","contrasts"))
other <- subset(old,flag=="GST_local_clean_gain")
keys <- c("mark","sex","batch","control","mutant")
changes <- merge(pairs,other,by=keys,suffixes=c("_new","_old"))
stopifnot(nrow(changes)==nrow(pairs))
changes$difference <- changes$contrast_new-changes$contrast_old
print(changes[c(keys,"contrast_new","contrast_old","difference")])
print(records$mean[3]-sum(records$mean[1:2]))
write_precise(pairs,file.path(local_tables,"restored_pairs.tsv"))
write_precise(changes,file.path(local_tables,"pool_changes.tsv"))
cat("Saved 12 restored pool comparisons and the three paired intervals in",local_tables,"\n")
