# 62_mixture_critique/section_62w2_target_ties.R
# Could count-based equality at the gain cutoff change the apparent chemical split?
# Unit    A normal gain in a 500 bp window and its CpGs in the original strand release.
# Inputs  53g word grids, 56a sample draws, 62t3 exact gain decisions and 62v–w results.
# Outputs 62_mixture_critique/tables/sampling_count_{draws,support,impact}.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62w2_target_ties.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/pool_strands.R")
plan <- read.delim(file.path(out,"rescreen_pools.tsv"))
boundary <- read.delim(file.path(out,"rescreen_boundary.tsv"))
members <- readRDS(file.path(out,"sampling_membership.rds"))
fits <- readRDS(file.path(out,"sampling_fits.rds"))
sites <- read.delim(file.path(out,"sampling_sites.tsv.gz"))
support <- read.delim(file.path(out,"sampling_support.tsv"))
old <- read.delim(file.path(out,"sampling.tsv"))
data <- paired_strands()
seed <- 548109L
rates <- c(target=.15,uniform=.005)

# 1. Only baseline screens entered 56a. A new gain may have already
# been sampled because it belonged to another screen. Replay the
# original two draws per site before counting unmeasured candidates.
key <- plan %>% filter(exclude=="none") %>%
  transmute(screen,code=paste0(P12,3L-as.integer(substr(source,2,2)))) %>% distinct()
ties <- boundary %>% filter(gain_changed) %>% inner_join(key,by="screen",relationship="many-to-one")
stopifnot(all(ties$count_gain),all(ties$fraction=="20"))
print(ties %>% select(code,chrom,start,n,stored_change,change))
np <- reticulate::import("numpy",convert=FALSE)
random <- np$random$default_rng(seed)
roster <- read.delim("56_direction/tables/em_draws.tsv")
flags <- paste0(rep(c("gain","loss"),each=4),screens)
affected <- list()
for (i in seq_len(max(match(ties$chrom,autosomes)))) {
  chr <- autosomes[i]
  draws <- array_from_file(random$random(reticulate::tuple(roster$common[i],2L)))
  if (!chr %in% ties$chrom) next
  g <- word_population(chr)
  stopifnot(roster$chrom[i]==chr,length(g$region)==nrow(draws))
  active <- Reduce("|",g$masks[flags])[g$region]
  target <- active & draws[,1]<rates["target"]
  uniform <- draws[,2]<rates["uniform"]
  pos <- g$grid[g$sub]
  old_sites <- sites$pos0[sites$chrom==chr]
  stopifnot(all(pos[target | uniform]==old_sites))
  for (j in which(ties$chrom==chr)) {
    take <- which(g$windows$start[g$region]==ties$start[j])
    stopifnot(length(take)==ties$n[j])
    affected[[length(affected)+1L]] <- data.frame(chrom=chr,pos0=pos[take],code=ties$code[j],
      original_target=target[take],exact_target=draws[take,1]<rates["target"],
      uniform=uniform[take],draw=draws[take,1],measured=target[take] | uniform[take])
  }
}
draws <- bind_rows(affected)
print(draws)
write_precise(draws,file.path(out,"sampling_count_draws.tsv"))
cat(sum(draws$exact_target & !draws$measured),"additional target CpGs lack a release\n")

# 2. Keep the returned panel and original subdivisions fixed. Add
# newly eligible sites to a comparison only when all eight strand
# depths (two strands, two assays, two pools) permit it.
trial <- sites
for (i in seq_len(nrow(ties))) {
  name <- paste0("gain",ties$code[i])
  hit <- trial$chrom==ties$chrom[i] & trial$start==ties$start[i]
  stopifnot(!any(data$panel[[name]][hit]))
  data$panel[[name]][hit] <- TRUE
}
depths <- setNames(lapply(pair_keys,function(pair) pair_depth(data,pair)),pair_keys)
sensitivity <- list()
for (i in seq_len(nrow(support))) {
  job <- support[i,]
  sample <- job$sample
  draw <- switch(sample,target=sites$tail,uniform=sites$background,
    target_only=sites$tail & !sites$background,uniform_only=sites$background & !sites$tail,
    sites$tail & sites$partition==as.integer(sub("partition","",sample)))
  tag <- paste(sample,job$pair,job$screen,sep="_")
  ids <- which(draw & data$panel[[paste0("gain",job$screen)]] & depths[[job$pair]]$both>=1L)
  prior <- members[[tag]]
  if (!identical(ids,prior)) {
    y <- paired_response(data,job$pair,ids,"pool")
    response <- cbind(y,M_minus_H=y[,"M"]-y[,"H"],M_minus_halfT=y[,"M"]-.5*y[,"T"])
    fits[[tag]] <- strand_fit(data$design[ids,],response,data$chrom[ids],check=TRUE)
  }
  sensitivity[[i]] <- data.frame(job[1:3],old_n=length(prior),new_n=length(ids),
                                  added=length(setdiff(ids,prior)),removed=length(setdiff(prior,ids)))
}
counts <- bind_rows(sensitivity)
print(counts %>% filter(added>0 | removed>0))
write_precise(counts,file.path(out,"sampling_count_support.tsv"))

# 3. Pair the chromosome omissions exactly as in 62w. Compare signs
# and interval decisions as well as the sizes of the estimates.
estimates <- list()
for (sample in unique(support$sample)) {
  i <- which(support$sample==sample)
  estimates[[sample]] <- Reduce("+",lapply(fits[i],function(m) m[,"A",]))/length(i)
}
estimates$uniform_minus_target <- estimates$uniform-estimates$target
estimates$disjoint_difference <- estimates$uniform_only-estimates$target_only
new <- bind_rows(lapply(names(estimates),function(sample) {
  a <- genomic_interval(estimates[[sample]])
  data.frame(sample,term=a$measure,a[c("value","lo","hi")])
}))
impact <- old %>% left_join(new,by=c("sample","term"),suffix=c("_original","_count"),
                            relationship="one-to-one") %>%
  mutate(delta=value_count-value_original,sign_change=sign(value_original)!=sign(value_count),
         interval_change=sign(lo_original)!=sign(lo_count) | sign(hi_original)!=sign(hi_count))
print(impact %>% filter(term=="M_minus_H",!startsWith(sample,"partition")))
print(table(sign_change=impact$sign_change,interval_change=impact$interval_change))
write_precise(impact,file.path(out,"sampling_count_impact.tsv"))
cat("Saved",nrow(impact),"comparisons after count-based gain decisions in",out,"\n")
