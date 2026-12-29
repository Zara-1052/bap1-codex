# 24_scale/section_24a0_identity.R
# Which public library and date actually correspond to each plotted track?
# Unit: paired fragment coverage in a 50 bp chr19 bin, by preparation.
# Inputs: public run IDs from 20a, 02a tracks and retained adult fragments.
# Outputs: tables/track_identity_chr19.tsv and the complete candidate matrix.
# Working directory: research/R
# Rscript 24_scale/section_24a0_identity.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "24_scale/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
chromosome <- "chr19"
fai <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
n_bins <- fai[V1==chromosome,V2]%/%50L+1L
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[stage=="adult" & role=="primary"]
assays <- c(ub="H2AK119ub",ac="H3K27ac",me3="H3K27me3")

# 24a0.1  Reconstruct each public profile from all proper fragments ----
# The plotting workflow counted every overlapped 50 bp bin, including
# repeated endpoints. Do not apply the MAPQ or midpoint rules from 22d.
fragment_coverage <- function(path) {
  pairs <- read_parquet(path,c("ch","left","span"))
  keep <- pairs$ch == as.integer(sub("chr","",chromosome))
  start <- pairs$left[keep]
  end <- start+pairs$span[keep]
  first <- start%/%50L + 1L
  after <- (end-1L)%/%50L + 2L
  cumsum(tabulate(first,nbins=n_bins) - tabulate(after,nbins=n_bins))
}
plotted <- function(path) {
  runs <- read_bigwig(path,chromosome)
  count <- ceiling((runs$end-runs$start)/50L)
  idx <- rep(runs$start%/%50L,count)+sequence(count)
  values <- numeric(n_bins)
  values[pmin(idx,n_bins)] <- rep(runs$value,count)
  values
}

# 24a0.2  Search all candidates of the same mark, including the other genotype ----
# A broad shared profile can produce a high correlation. Keep the runner-up
# and the assumed relationship visible. The date follows the winning ID.
matches <- matrices <- list()
for (k in names(assays)) {
  prefix <- paste0(assays[k],"Late")
  candidates <- public[startsWith(public_name,prefix)][order(public_name)]
  folder <- if(k=="me3") "opus/fragments_me3_adult" else "fragments"
  paths <- file.path(work,"retained",folder,paste0(candidates$run_accession,".parquet"))
  y <- vapply(paths,fragment_coverage,integer(n_bins))
  colnames(y) <- candidates$public_name
  chosen <- tracks[mark==k][order(condition,replicate)]
  x <- vapply(chosen$path,plotted,numeric(n_bins))
  rho <- cor(x,y)
  assumed <- paste0(prefix,ifelse(chosen$condition=="ctrl","Ctrl","Mut"),chosen$replicate)
  order_r <- t(apply(rho,1L,order,decreasing=TRUE))
  top <- candidates$public_name[order_r[,1L]]
  idx <- seq_len(nrow(rho))
  stopifnot(!anyDuplicated(top),all(assumed %in% candidates$public_name))
  candidates_date <- setNames(candidates$collection_date,candidates$public_name)
  matches[[k]] <- data.table(mark=unname(assays[k]),track=basename(chosen$path),assumed_public=assumed,
       best_public=top,r_best=rho[cbind(idx,order_r[,1L])],r_second=rho[cbind(idx,order_r[,2L])],
       r_assumed=rho[cbind(idx,match(assumed,colnames(y)))],matches_assumption=(assumed==top),
       assumed_date=candidates_date[assumed],best_date=candidates_date[top])
  matrices[[k]] <- cbind(matches[[k]][,.(track,mark)],as.data.table(rho))
  print(matches[[k]][,.(track,best_public,r_best,r_second,matches_assumption)])
  gc()
}
registered <- rbindlist(matches)
write_precise(registered,file.path(out,"track_identity_chr19.tsv"))
write_precise(rbindlist(matrices,fill=TRUE),file.path(out,"track_identity_chr19_matrix.tsv"))
cat(sum(!registered$matches_assumption),"track labels differed. Saved correlations in",out,"\n")
