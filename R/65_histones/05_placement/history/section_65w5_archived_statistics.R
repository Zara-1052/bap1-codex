# 65_histones/05_placement/history/section_65w5_archived_statistics.R
# Historical error only. What did the permutation stars and heatmap
# colours measure, and do those two statistics have the same sign?
# Unit    One ordered query and target comparison within one matrix.
# Inputs  65w staged BEDs and 65w2 pair draws, 31i3 one-hit draws and 31b mask.
# Outputs 65_histones/05_placement/history/{statistics,base_effects,
#         spatial_display}.tsv, before any correction to placement.
# From research/R in mariner_env run
# Rscript 65_histones/05_placement/history/section_65w5_archived_statistics.R

source("65_histones/05_placement/allowed_starts.R")
source("shared/precision.R")
folder <- "65_histones/05_placement"
out <- file.path(folder,"history")
study_root <- "/data2/rs_256/workdir/overlap/runs"
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
# The adult cross-mark draw set was regenerated in 31i3. Reuse it
# instead of treating the duplicated 64-cell audit as a new experiment.
histones <- spatial_inputs("crosswise","fullpeak",study_root,mask)
adult <- list(fullpeak=histones$queries,universe=histones$spaces)
age <- readRDS(file.path(folder,"tables","S1G_candidate.rds"))$masked
variant <- readRDS(file.path(folder,"tables","H2AZ.rds"))$masked
measured <- list(adult=adult,S1G_candidate=age,H2AZ=variant)

# 1. Recalculate observed counts independently from the full interval
# lists. S1G and H2A.Z counted every overlapping pair. The eight-mark
# panel allowed only one hit per query, regardless of target count.
measure <- function(q,targets,once) {
  count <- vapply(targets,function(t) countOverlaps(as_ranges(q),as_ranges(t)),integer(nrow(q)))
  any_hit <- colSums(count>0L)
  pairs <- colSums(count)
  data.frame(target=names(targets),any_hit,pair_hits=pairs,observed=if (once) any_hit else pairs)
}
example <- measure(age$fullpeak$GenoLate_dn,age$fullpeak,FALSE)
print(example)

# 2. Both tails include the observation. Add a single count after
# doubling the smaller tail. Zero-variance cells had z set to zero.
# Preserve the zero-observation floor and undefined positive/zero ratio.
summarize_draws <- function(obs,draws) {
  stopifnot(nrow(draws)==10000L,identical(colnames(draws),obs$target))
  mu <- colMeans(draws)
  sigma <- apply(draws,2,sd)
  lower <- colSums(sweep(draws,2,obs$observed,"<="))
  upper <- colSums(sweep(draws,2,obs$observed,">="))
  p <- pmin(1,(2*pmin(lower,upper)+1)/(nrow(draws)+1))
  z <- ifelse(sigma>0,(obs$observed-mu)/sigma,0)
  ratio <- ifelse(obs$observed==0,-10,
           ifelse(mu>0,pmin(10,pmax(-10,log2(obs$observed/mu))),NA_real_))
  data.frame(obs,null_mean=mu,null_sd=sigma,z,p_perm=p,log2OE_perm=ratio,
             lower_tail=lower,upper_tail=upper)
}

# 3. The colours used base pairs clipped to the query's own mark
# or contrast background. A pair count can be large even if the
# actual overlapping sequence within this footprint is short.
coverage_sizes <- function(query,space,targets) {
  covered <- function(d) sum(as.numeric(width(d)))
  union <- lapply(targets,function(z) reduce(as_ranges(z)))
  footprint <- as_ranges(space)
  before <- vapply(union,covered,numeric(1))
  within <- lapply(union,function(z) GenomicRanges::intersect(z,footprint))
  after <- vapply(within,covered,numeric(1))
  n <- covered(footprint)
  a <- vapply(within,function(z) covered(GenomicRanges::intersect(within[[query]],z)),numeric(1))
  b <- after[query]-a
  c <- after-a
  neither <- n-after[query]-after+a
  stopifnot(all(a>=0),all(b>=0),all(c>=0),all(neither>=0))
  expected <- after[query]*after/n
  clip <- function(x) pmax(-10,pmin(10,x))
  data.frame(target=names(targets),background_bp=n,query_bp_before=unname(before[query]),
      query_bp_after=unname(after[query]),target_bp_before=before,target_bp_after=after,overlap_bp=a,
      expected_bp=expected,log2FE=ifelse(a==0,-10,clip(log2(a/expected))),
      log2OR=clip(log2((a+.5)*(neither+.5)/((b+.5)*(c+.5)))),jaccard=a/(a+b+c))
}

# 4. Preserve the two kinds of hypothesis family. Diagonal self-pairs
# remain in the BH correction. No restored P value tests a legal start.
one_family <- function(study,mode,inputs) {
  targets <- inputs[[mode]]
  once <- study=="adult"
  tables <- list()
  for (name in names(targets)) {
    q <- targets[[name]]
    key <- if (once) name else sub("_(up|dn)$","",name)
    space <- inputs$universe[[key]]
    obs <- measure(q,targets,once)
    if (once) {
      file <- file.path("31_panels/historical/spatial_draws",paste0("crosswise_fullpeak_",name,".rds"))
      draws <- readRDS(file)
    } else {
      file <- file.path(out,"draws",paste0(study,"_",mode,"_",name,".rds"))
      replay <- readRDS(file)
      stopifnot(identical(as.numeric(replay$observed),obs$observed),
                identical(replay$widths,q$end-q$start))
      draws <- replay$counts
    }
    counts <- summarize_draws(obs,draws)
    bp <- coverage_sizes(name,space,targets)
    stopifnot(identical(bp$target,counts$target))
    tables[[name]] <- data.frame(study,geometry=mode,query=name,n_query=nrow(q),
           query_hits_own_space=sum(hits(q,space)),counts,bp[setdiff(names(bp),"target")])
    cat(format(Sys.time()),study,mode,name,"observed and permuted counts recovered\n")
  }
  family <- do.call(rbind,tables)
  family$padj <- p.adjust(family$p_perm,"BH")
  family$opposing_sign <- sign(family$z)!=sign(family$log2OR)
  family
}
all <- rbind(one_family("adult","fullpeak",adult),one_family("S1G_candidate","fullpeak",age),
             one_family("H2AZ","summit",variant),one_family("H2AZ","fullpeak",variant))
write_precise(all,file.path(out,"statistics.tsv"))
bp <- all[c("study","geometry","query","target","background_bp","query_bp_before","query_bp_after",
            "target_bp_before","target_bp_after","overlap_bp","log2OR","z","opposing_sign")]
other <- sub("_.*","",bp$query)!=sub("_.*","",bp$target)
print(with(bp[other,],table(study,geometry,opposing_sign)))
write_precise(bp,file.path(out,"base_effects.tsv"))

# 5. Reproduce the exact display labels and the 98th percentile
# colour limit. Retain a warning with the historical significance.
all$stars <- ifelse(all$padj<.001,"***",ifelse(all$padj<.01,"**",ifelse(all$padj<.05,"*","")))
all$label <- paste0(sprintf("%+.1f",all$log2OR),all$stars)
all$limit <- ave(abs(all$log2OR),all$study,all$geometry,FUN=function(v)
                   max(.001,quantile(v,.98,na.rm=TRUE)))
all$display_value <- pmin(all$limit,pmax(-all$limit,all$log2OR))
all$warning <- "Historical prefix null is invalid"
write_precise(all,file.path(out,"spatial_display.tsv"))
cat("Saved",nrow(all),"historical metrics and display rows in",out,"\n")
