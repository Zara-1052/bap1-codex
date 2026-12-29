# 27_esc/section_27n_starting_levels.R
# Do starting levels explain a difference between absolute and relative
# H3K27me3 changes? How different are active and intergenic comparisons?
# Unit: a pair-specific estimate, or their average, at fixed weights.
# Inputs: 27i independent 50 kb counts and scale factors, 27j weights.
# Outputs: tables/joint/ starting and ending levels, additive components,
# interval estimates, chromosome omissions and shared-site counts.
# Working directory: research/R
# Rscript 27_esc/section_27n_starting_levels.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- "27_esc/tables"
out <- file.path(root,"joint")
dir.create(out,showWarnings=FALSE)
sites <- fread(file.path(root,"calibration/conway_ev_50kb_counts.tsv.gz"))
meta <- fread(file.path(root,"calibration/conway_ev_scales.tsv"))[mark=="tri"]
models <- readRDS(file.path(root,"selection/conway_ev_50_all_averages.rds"))
chromosomes <- sort(unique(sites$chrom),method="radix")
populations <- c("active_upper","intergenic_upper")
methods <- c("raw","local","input","initial")
stopifnot(identical(meta$rep,rep(1:2,2L)),identical(meta$cell,rep(c("vec_wt","vec_ko"),each=2L)))
counts <- as.matrix(sites[,meta$gsm,with=FALSE])
calibrated <- sweep(counts,2L,meta$rx_factor,"*")
log_cpm <- log2(sweep(counts+.5,2L,meta$cpm_factor,"*"))

# 27n.1  Separate initial coverage and subsequent fold response ----
# If g denotes relative growth KO/WT − 1 then the additive difference
# between arms has two terms. One uses average growth times the WT
# difference. The other uses average WT abundance times the growth
# difference. Compute the terms within each pair before averaging.
parts <- function(weights) {
  w <- sweep(weights,2L,colSums(weights),"/")
  value <- crossprod(w,calibrated)
  wt <- value[,1:2]
  ko <- value[,3:4]
  growth <- ko/wt-1
  difference <- function(x) as.numeric(x[1L,]-x[2L,])
  initial <- colMeans(growth)*difference(wt)
  relative <- colMeans(wt)*difference(growth)
  additive <- difference(ko-wt)
  stopifnot(max(abs(additive-initial-relative))<1e-9)
  local <- crossprod(w,log_cpm[,3:4]-log_cpm[,1:2])
  terms <- rbind(ratio=difference(log2(1+growth)),meanlog=difference(local),rx_difference=additive,
             WT_difference=difference(wt),WT_component=initial,growth_component=relative,
             WT_high=wt[1L,],WT_low=wt[2L,],KO_high=ko[1L,],KO_low=ko[2L,])
  terms <- cbind(terms,rowMeans(terms))
  colnames(terms) <- c("EV_1","EV_2","EV")
  terms
}
example <- parts(models[["active_upper local"]]$weights)
print(example)

# 27n.2  Recalculate the active-minus-intergenic difference in each omission ----
# Some active windows are intergenic. Their contributions to both groups
# have to be omitted together when checking the joint contrast.
keys <- as.data.table(expand.grid(metric=rownames(example),contrast=colnames(example),
                                  stringsAsFactors=FALSE))
summaries <- details <- membership <- list()
for (method in methods) {
  weights <- lapply(populations,function(x)models[[paste(x,method)]]$weights)
  a <- rowSums(weights[[1L]])>0
  b <- rowSums(weights[[2L]])>0
  membership[[method]] <- data.table(model=method,active=sum(a),intergenic=sum(b),joint=sum(a & b))
  changes <- lapply(weights,function(w) {
    current <- as.vector(parts(w))
    deleted <- vapply(chromosomes,function(chr)as.vector(parts(w*(sites$chrom!=chr))),numeric(length(current)))
    cbind(estimate=current,deleted)
  })
  names(changes) <- populations
  changes$active_minus_intergenic <- changes$active_upper-changes$intergenic_upper
  for (type in names(changes)) {
    current <- changes[[type]]
    estimate <- current[,1L]
    omit <- current[,-1L]
    n <- ncol(omit)
    margin <- qt(.975,n-1L)*(n-1L)*apply(omit,1L,sd)/sqrt(n)
    row <- cbind(model=method,selection=type,keys)
    id <- paste(method,type)
    summaries[[id]] <- cbind(row,estimate,low=estimate-margin,high=estimate+margin)
    details[[id]] <- cbind(row,as.data.table(omit))
  }
}
effects <- rbindlist(summaries)
print(effects[model=="local" & contrast=="EV" & metric %in% c("ratio","WT_component","growth_component")])
write_precise(effects,file.path(out,"conway_ev_joint_checks.tsv"))
write_precise(rbindlist(details),file.path(out,"conway_ev_joint_omissions.tsv"))
write_precise(rbindlist(membership),file.path(out,"conway_ev_joint_membership.tsv"))
cat("Saved additive components and between-population differences in",out,"\n")
