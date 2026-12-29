# 61_state_mixture/section_61ac_cell_weights.R
# How much of the P4–7 versus P14 comparison could reflect differences along the atlas trajectory?
# Unit: one normal nucleus within its age, sex and annotated population.
# Inputs: 61a state and site metadata, original normal cell annotation file.
# Outputs: 61_state_mixture/tables/cell_contributions.tsv.gz, cell_balance.tsv, common_support.tsv, anchor_order.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61ac_cell_weights.R

source("shared/formats.R")
source("shared/precision.R")
source("14_perturbations/gene_comparisons.R")
source("61_state_mixture/states.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
states <- read.delim(file.path(out,"states.tsv"))
path <- file.path(atlas_files,"Mouse_Cereb_ATAC_Cell_info.txt")
differentiating <- c("P04diff","P07diff","P14diff")
rules <- data.frame(rule=c("time","coarse","time_depth","depth"),width=c(.025,.05,.025,0),
                    depth_bins=c(1L,1L,3L,3L))
data.table::setDTthreads(1L)

# 1. Join through library and annotation, keeping the original one-based
# matrix column before any filtering. The decoder preserves published
# decimal values at pseudotime and depth boundaries.
source_info <- read.delim("42_lineage/tables/reference_sources.tsv")
stopifnot(digest::digest(file=path,algo="sha256",serialize=FALSE)==
            source_info$sha256[source_info$file==basename(path)])
pd <- reticulate::import("pandas",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
fields <- c("Cell","Lib","Cell_type","Dev_stage","Sex","Pseudotime_GC","nFrags","TSSEnrichment",
            "DoubletScore","NucleosomeRatio")
atlas <- reticulate::py_to_r(pd$read_csv(path,sep="\t",low_memory=FALSE,usecols=as.list(fields)))
atlas$column <- seq_len(nrow(atlas))
atlas$key_id <- paste(atlas$Lib,atlas$Cell_type,sep=":")
selected <- atlas$key_id %in% states$key_id
cells <- atlas[selected,]
excluded <- atlas[!selected,]
cells$state <- states$state[match(cells$key_id,states$key_id)]
stopifnot(!anyDuplicated(cells$Cell),nrow(cells)==sum(states$n))
for (j in seq_len(nrow(states))) {
  i <- which(cells$key_id==states$key_id[j])
  stopifnot(length(i)==states$n[j],sum(cells$nFrags[i])==states$depth[j],all(cells$Sex[i]==states$Sex[j]))
}
cat(nrow(cells),"nuclei represented and",nrow(excluded),"outside these states\n")
cells$w_equal <- 1/states$n[match(cells$key_id,states$key_id)]
focus <- which(cells$state %in% differentiating)
stopifnot(all(cells$Pseudotime_GC[focus]>=0 & cells$Pseudotime_GC[focus]<=1))
write_precise(elements[elements$clear & elements$away,"order",drop=FALSE],file.path(out,"anchor_order.tsv"))

# 2. Within each stratum, take the smallest observed fraction across all
# six libraries. Give each library that distribution, normalized to sum to one.
match_cell_distributions <- function(d,width,n_depth) {
  time <- if (width>0) as.integer(d$Pseudotime_GC/width) else rep(0L,nrow(d))
  depth <- quantile_band(d$nFrags,n_depth)-1L
  stratum <- time*n_depth+depth
  counts <- table(stratum,d$Lib)
  stopifnot(ncol(counts)==6L)
  fraction <- sweep(counts,2,colSums(counts),"/")
  common <- apply(fraction,1,min)
  mass <- reticulate::py_to_r(np$sum(array(common)))
  target <- common/mass
  i <- match(stratum,rownames(counts))
  j <- match(d$Lib,colnames(counts))
  weight <- target[i]/counts[cbind(i,j)]
  observed <- tapply(weight,list(stratum,d$Lib),sum,default=0)
  stopifnot(all(is.finite(weight)),min(weight)>=0,max(abs(observed-target))<1e-12)
  detail <- data.frame(stratum=as.integer(rownames(counts)),as.data.frame.matrix(counts),
                       target=target,pooled_min_mass=mass,row.names=NULL)
  list(weights=weight,detail=detail)
}
support <- list()
for (k in seq_len(nrow(rules))) {
  rule <- rules$rule[k]
  fit <- match_cell_distributions(cells[focus,],rules$width[k],rules$depth_bins[k])
  weights <- numeric(nrow(cells))
  weights[focus] <- fit$weights
  cells[[paste0("w_",rule)]] <- weights
  support[[rule]] <- data.frame(fit$detail,context=rule)
  cat(rule,sum(fit$detail$target>0),"common strata,",sum(weights>0),"positive contributions\n")
}

# 3. Compare the two extremes of pseudotime within each library's own
# fragment-depth deciles. Give each decile 10% total mass in each arm.
cells$w_low <- 0
cells$w_high <- 0
keys <- unique(cells$key_id[cells$state %in% c(differentiating,"P14mat","P63mat")])
for (key in keys) {
  i <- which(cells$key_id==key)
  band <- quantile_band(cells$nFrags[i],10L)
  stopifnot(length(unique(band))==10L)
  for (ids in split(i,band)) {
    sorted <- ids[order(cells$Pseudotime_GC[ids],cells$column[ids])]
    n <- length(sorted)%/%4L
    stopifnot(n>=8L)
    cells$w_low[head(sorted,n)] <- .1/n
    cells$w_high[tail(sorted,n)] <- .1/n
  }
}

# 4. Weight concentration, depth, TSS enrichment and trajectory position
# describe the support behind each reference. Report zero-weight exclusions.
summary <- list()
weight_fields <- grep("^w_",names(cells),value=TRUE)
for (key in sort(unique(cells$key_id),method="radix")) {
  d <- cells[cells$key_id==key,]
  for (field in weight_fields) {
    w <- d[[field]]
    if (!sum(w)) next
    stopifnot(abs(sum(w)-1)<1e-10)
    time <- d$Pseudotime_GC
    mean_time <- sd_time <- NA_real_
    if (all(is.finite(time))) {
      mean_time <- sum(w*time)
      sd_time <- sqrt(sum(w*(time-mean_time)^2))
    }
    summary[[length(summary)+1L]] <- data.frame(key_id=key,state=d$state[1],Sex=d$Sex[1],
      rule=sub("^w_","",field),present=sum(w>0),total=length(w),ess=1/sum(w*w),max_weight=max(w),
      mean_time=mean_time,sd_time=sd_time,depth=sum(w*d$nFrags),tsse=sum(w*d$TSSEnrichment),
      doublets=sum(w*d$DoubletScore),nuc=sum(w*d$NucleosomeRatio))
  }
}
summary <- do.call(rbind,summary)
print(subset(summary,state=="P14diff" & rule %in% c("equal","time","time_depth"),
             select=c(key_id,rule,present,total,ess,mean_time,depth)))
write_precise(do.call(rbind,support),file.path(out,"common_support.tsv"))
write_precise(summary,file.path(out,"cell_balance.tsv"))
write_precise(cells,file.path(out,"cell_contributions.tsv.gz"))
# The original sparse extractor read rounded weights from this text boundary.
write_precise(cells,file.path(out,"cell_contributions_model.tsv.gz"),digits=12L)
cat("Saved",nrow(summary),"normal weighting profiles to",out,"\n")
