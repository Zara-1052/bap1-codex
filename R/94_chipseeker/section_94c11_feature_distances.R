# 94_chipseeker/section_94c11_feature_distances.R
# Are adult H3K27me3 losses distributed like the peaks below threshold?
# Unit    A four-category probability distribution across tested peaks.
# Inputs  94c06 feature counts by change class and chromosome.
# Outputs 94_chipseeker/tables/{tv_distance.tsv,tv_deletions.tsv,share_differences.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c11_feature_distances.R

source("94_chipseeker/population.R")
tables <- readRDS(file.path(table_dir,"chromosome_counts.rds"))
selected <- subset(specifications,tss==1000L & filter=="primary" &
                  geometry %in% c("lab_summit","window401","fullpeak"))
pairings <- list(c("down","invariant"),c("up","invariant"),c("down","up"))

# 1. Divide each class by its own number of peaks. Total variation is
# half the sum of absolute category differences. A value of zero means
# that every category has the same share.
shares <- function(t,group) t[group,]/sum(t[group,])
distance <- function(t,a,b) sum(abs(shares(t,a)-shares(t,b)))/2
example <- subset(selected,label=="adult_H3K27me3" & geometry=="lab_summit")
adult <- tables[[comparison_id(example)]]$coarse
counts <- apply(adult,1:2,sum)
print(rbind(loss=shares(counts,"down"),remaining=shares(counts,"invariant")))
print(distance(counts,"down","invariant"))

# 2. Omit the same autosome or chrX from both classes, reconstruct
# both proportions and retain the interval without clipping it.
results <- deletions <- differences <- list()
for (k in seq_len(nrow(selected))) {
  meta <- selected[k,]
  x <- tables[[comparison_id(meta)]]$coarse
  total <- apply(x,1:2,sum)
  for (groups in pairings) {
    a <- groups[1]
    b <- groups[2]
    # The earlier P12 H2AK119ub table has no loss observations.
    if (sum(total[a,])==0L) next
    stopifnot(sum(total[b,])>0L)
    point <- distance(total,a,b)
    omitted <- vapply(dimnames(x)$chr,function(chr) distance(total-x[,,chr],a,b),numeric(1))
    interval <- chrom_interval(point,omitted)
    key <- data.frame(meta[c("gen","label","geometry")],a,b,row.names=NULL)
    id <- paste(meta$gen,meta$label,meta$geometry,a,b)
    results[[id]] <- data.frame(key,TV=point,lo=interval[2],hi=interval[3],row.names=NULL)
    deletions[[id]] <- data.frame(key,as.data.frame(t(omitted)),row.names=NULL)
    deltas <- shares(total,a)-shares(total,b)
    differences[[id]] <- data.frame(key,category=names(deltas),delta=deltas,
                               contribution=abs(deltas)/2,row.names=NULL)
  }
}
comparison <- do.call(rbind,results)
print(subset(comparison,grepl("K27me3",label)))
write_precise(comparison,file.path(table_dir,"tv_distance.tsv"))
write_precise(data.table::rbindlist(deletions,use.names=TRUE,fill=TRUE),file.path(table_dir,"tv_deletions.tsv"))
write_precise(do.call(rbind,differences),file.path(table_dir,"share_differences.tsv"))
cat("Saved",nrow(comparison),"distances and their category contributions in",table_dir,"\n")
