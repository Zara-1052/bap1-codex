# 62_mixture_critique/section_62d_heldout.R
# How much DNA redistribution would the strongest reproducible changes require?
# Unit    A selected tile in a fixed arm, evaluated in the opposite adult batch.
# Inputs  62a,b laboratory, pilot and reference profiles on the common CpG grid.
# Outputs 62_mixture_critique/tables/ranks.tsv.gz, chromosome_sums.tsv.gz, split_results.tsv, bounds.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62d_heldout.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
source("62_mixture_critique/physical_limits.R")
q <- readRDS(file.path(out,"windows.rds"))
lib <- read.delim(file.path(out,"libraries.tsv"))
dyads <- readRDS(file.path(out,"dyads.rds"))
atlas <- readRDS(file.path(out,"atlas.rds"))
y <- measured_percent(dyads$modified,dyads$depth)
whole <- readRDS(file.path(out,"lab_means.rds"))
percentages <- c(100,50,20,10,5)
draws <- chromosome_draws()
saveRDS(draws,file.path(out,"draws.rds"))

# 1. A is ranked toward the most negative adult change, B toward the
# most positive. This ranking uses mutant DNA in the screening batch.
# Only the other batch can provide a held-out adult measurement.
A <- rank_group(q,lib,whole,"11","A")
B <- rank_group(q,lib,whole,"11","B")
print(head(q[A,c("site","chrom","start","n","arm")]))
cat("Strongest tenth",length(choose_fraction(A,10)),length(choose_fraction(B,10)),"selected\n")

# 2. Retain the same sites in every contributing measurement. Four
# original pilot donors enter in control, mutant order within each batch.
mature <- measured_percent(atlas$modified[,seven],atlas$depth[,seven])
common <- window_means(dyads$index,cbind(y,mature),rowSums(!is.finite(mature))==0L)
pilot <- lapply(1:2,function(batch) {
  v <- dyads$pilot[,2L*(batch-1L)+1:2]
  window_means(dyads$index,cbind(y,v),rowSums(is.finite(v))==2L)
})
all_lab <- list(n=q$n,means=whole)
ranks <- chromosome <- splits <- pooled <- list()
for (code in screens) {
  order <- list(A=rank_group(q,lib,whole,code,"A"),B=rank_group(q,lib,whole,code,"B"))
  train <- screen_pools(lib,code,"adult","control",held=FALSE)
  other <- screen_pools(lib,code,"adult","mutant",held=FALSE)
  change <- rowMeans(whole[,other])-rowMeans(whole[,train])
  for (name in names(order)) {
    i <- order[[name]]
    ranks[[length(ranks)+1L]] <- data.frame(screen=code,arm=name,chrom=q$chrom[i],start=q$start[i],
      training_delta=change[i],rank=seq_along(i),total=length(i))
  }

  # 3. Select the tail before requiring reference support. Reuse the same
  # chromosome multiplicities for both sides and all four age assignments.
  for (panel in test_panels(lib,code,all_lab,common,pilot)) {
    tag <- panel$meta
    for (pct in percentages) {
      estimates <- support <- list()
      for (name in names(order)) {
        eligible <- choose_fraction(order[[name]],pct)
        i <- eligible[panel$n[eligible]>0]
        support[[paste0(name,"_selected")]] <- length(eligible)
        support[[paste0(name,"_supported")]] <- length(i)
        support[[paste0(name,"_dyads")]] <- sum(panel$n[i])
        sampled <- chromosome_means(q$chrom[i],panel$values[i,,drop=FALSE],draws)
        chromosome[[length(chromosome)+1L]] <- data.frame(tag,pct=pct,panel=name,chrom=1:19,sampled$stats)
        estimates[[name]] <- sampled$means
      }
      metrics <- physical_limits(estimates$A,estimates$B)
      splits[[length(splits)+1L]] <- data.frame(tag,pct=pct,as.data.frame(support),
                                                as.data.frame(lapply(metrics,"[",1L)))
      batches <- if (tag$spec=="pilot") as.character(tag$batch) else c(tag$batch,"both")
      for (batch in batches) {
        label <- paste(tag$spec,tag$assay,tag$unit,pct,batch,sep="/")
        pooled[[label]] <- c(pooled[[label]],list(estimates))
      }
    }
  }
  cat(code,"finished",length(splits),"assignment and support combinations so far\n")
}

# 4. Average group levels across screens before computing nonlinear
# limits. With a common genotype offset, a unit shift can supply at most
# 200 points of B minus A. Half the observed contrast is thus a lower
# bound on total variation expressed in percent of the DNA.
summaries <- lapply(names(pooled),function(label) {
  fields <- strsplit(label,"/",fixed=TRUE)[[1]]
  pairs <- pooled[[label]]
  stopifnot(length(pairs)==if (fields[5]=="both") 4L else 2L)
  average <- function(side) Reduce("+",lapply(pairs,"[[",side))/length(pairs)
  values <- physical_limits(average("A"),average("B"))
  bounds <- t(vapply(values,interval,numeric(2L)))
  data.frame(spec=fields[1],assay=fields[2],unit=fields[3],pct=as.integer(fields[4]),batch=fields[5],
    term=names(values),value=vapply(values,"[",0,1L),lower=bounds[,1],upper=bounds[,2],row.names=NULL)
})
report <- do.call(rbind,summaries)
by_chromosome <- as.data.frame(data.table::rbindlist(chromosome,fill=TRUE,use.names=TRUE))
by_split <- as.data.frame(data.table::rbindlist(splits,fill=TRUE,use.names=TRUE))
print(subset(report,spec=="all" & unit=="mean" & batch=="both" & pct %in% c(10,100) &
             term %in% c("delta_A","delta_B","contrast","TV_allow_offset","replace_control")))
write_precise(do.call(rbind,ranks),file.path(out,"ranks.tsv.gz"))
write_precise(by_chromosome,file.path(out,"chromosome_sums.tsv.gz"))
write_precise(by_chromosome,file.path(out,"chromosome_sums_model.tsv.gz"),digits=12L)
write_precise(by_split,file.path(out,"split_results.tsv"))
write_precise(report,file.path(out,"bounds.tsv"))
cat(nrow(report),"physical limits and marker summaries saved to",out,"\n")
