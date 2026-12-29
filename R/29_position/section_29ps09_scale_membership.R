# 29_position/section_29ps09_scale_membership.R
# Can all genes be compared on logarithmic and percentile scales?
# Unit    one expressed internal block in a gene with at least two such blocks
# Inputs  29c15 block profiles, 29ps03 K36 assignment roles
# Outputs 29_position/tables/exposure/ retained blocks, nonpositive signals, rank ties and rescaling checks
# From research/R in mariner_env run
# Rscript 29_position/section_29ps09_scale_membership.R

library(data.table)
setDTthreads(1L)
source("29_position/position_scales.R")
out <- scale_root
dir.create(file.path(out,"earlier"),recursive=TRUE,showWarnings=FALSE)
data <- position_data("initial")
blocks <- data$blocks
raw <- data$signal$k36
plans <- k36_roles()

# 29ps09.1  A pure logarithm requires positive values in every library ----
# If even one otherwise eligible block fails, omit its gene
# from all three scales for comparability. Keep its identity.
interior <- blocks[,sum(internal),by=id]
use <- blocks$expressed & blocks$internal & interior$V1[match(blocks$id,interior$id)]>=2L
stopifnot(sum(use)==11509L,uniqueN(blocks$id[use])==1451L)
zero <- which(raw<=0 & use,arr.ind=TRUE)
excluded <- cbind(blocks[zero[,1L],.(id,name,block,chrom,start,end)],
                sample=colnames(raw)[zero[,2L]],signal=raw[zero])
print(excluded)
write_precise(excluded,file.path(out,"nonpositive.tsv"))
positive <- use & !blocks$id %in% excluded$id
d <- copy(blocks[positive])
d[,c("first","last"):=list(FALSE,FALSE)]
value <- raw[positive,]
stopifnot(all(d$expressed & d$internal),min(d[,.N,by=id]$N)>=2L)
cat(uniqueN(d$id),"positive genes and",nrow(d),"blocks\n")

# 29ps09.2  Test the effect of a uniform library multiplier ----
# The ordinary logarithm adds a constant per library. Ranking
# preserves the exact order. Log2(1 + signal) does neither at
# low signal. Compute the ranks before any tie exclusions.
multiplier <- 2^seq(-1.5,1.5,length.out=ncol(value))
changed <- sweep(value,2L,multiplier,"*")
transformed <- checks <- list()
for (scale in scales) {
  z <- k36_scale(value,scale)
  alternative <- k36_scale(changed,scale)
  spread <- apply(alternative-z,2L,sd)
  checks[[scale]] <- data.table(method=scale,sample=colnames(value),multiplier,
       sd_difference=spread,maximum=apply(abs(alternative-z),2L,max))
  if (scale=="usual") stopifnot(max(abs(z-data$logs$k36[positive,]))<1e-8)
  if (scale=="pure_log") stopifnot(max(spread)<1e-9)
  if (scale=="rank") stopifnot(all(z==alternative))
  transformed[[scale]] <- z
}
print(rbindlist(checks)[,.(largest=max(sd_difference)),by=method])
write_precise(rbindlist(checks),file.path(out,"multiplier.tsv"))

# 29ps09.3  Identify genes with no distinct pair in a rotation ----
# Discrete percentile changes can coincide at both available
# blocks. The amended analysis uses a common set across all
# 108 assignments, retaining ranks from the full positive pool.
ties <- list()
for (scale in scales) {
  x <- transformed[[scale]]
  for (i in seq_along(plans)) {
    take <- plans[[i]]$selected
    score <- rowMeans(x[,6L+take]-x[,take])
    pair <- block_pair(d,"internal",score)
    missing <- setdiff(d$id,d$id[pair$h])
    for (gene in missing) {
      j <- which(d$id==gene)
      stopifnot(uniqueN(rounded_change(score[j]))==1L)
      ties[[length(ties)+1L]] <- data.table(method=scale,split=i-1L,gene=gene,blocks=length(j))
    }
  }
}
tied <- rbindlist(ties)
if (!nrow(tied)) tied <- data.table(method=character(),split=integer(),gene=character(),blocks=integer())
print(tied)
stopifnot(uniqueN(tied$gene)<.05*uniqueN(d$id))
common <- !d$id %in% tied$gene
membership <- blocks[,.(id,name,block,ordinal,chrom,bp)]
membership[,included:=use]
membership[,all_positive:=positive]
membership[,all_distinct:=positive & !id %in% tied$gene]
write_precise(tied,file.path(out,"position_scales_ties.tsv"))
write_precise(membership,file.path(out,"scale_membership.tsv.gz"))
saveRDS(list(d=d,measurements=transformed,eligible=which(positive),common=common),
        file.path(out,"positive_blocks.rds"))
cat(uniqueN(d$id[common]),"genes with a distinct pair in every assignment. Saved in",out,"\n")
