# 65_methylation_panels/section_65p07b_pool_coupling.R
# How strongly do the two changes anticorrelate within a single genotype?
# Unit    A pair of pools on the same set of eligible adult gene intervals.
# Inputs  07c adult counts and 65p07 eligibility.
# Outputs 65_methylation_panels/tables/ pool_contrasts.tsv, all_pool_pairs.tsv,
#         pool_pair_ranges.tsv and pool_pair_ranks.rds.
# From research/R run   Rscript 65_methylation_panels/section_65p07b_pool_coupling.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/pool_fractions.R")
counts <- pool_genes()
membership <- read_panel_file("pool_gene_membership.tsv.gz")
genes <- filter(counts,analysis)
stopifnot(identical(genes$source_idx,membership$source_idx[membership$analysis]))
samples <- c(paste0("ctrl-",pair_ids),paste0("mut-",pair_ids))

# 1. The same cytosines contribute to both quantities. Contrast
# batches within control females as an example. This removes genotype
# differences but leaves batch and other between-pool variation.
mc <- vapply(samples,function(s) within_pool(genes,s,"mc"),numeric(nrow(genes)))
hmc <- vapply(samples,function(s) within_pool(genes,s,"hmc"),numeric(nrow(genes)))
dm <- 100*(mc[,"ctrl-F-B2"]-mc[,"ctrl-F"])
dh <- 100*(hmc[,"ctrl-F-B2"]-hmc[,"ctrl-F"])
print(head(data.frame(gene=genes$name,dm,dh)))
cat("Control female, B2 minus B1, Spearman rho",cor(dm,dh,method="spearman"),"\n")

# 2. Reversing both differences leaves rho unchanged and exchanges
# quadrants. Reproduce the orientations of the first 12 comparisons.
selected <- list()
for (gt in c("ctrl","mut")) {
  for (sex in c("F","M")) {
    name <- sprintf("within %s %s: B2 - B1",gt,sex)
    selected[[name]] <- c(paste(gt,sex,"B2",sep="-"),paste(gt,sex,sep="-"))
  }
  for (batch in c("-B1","-B2")) {
    name <- sprintf("within %s batch%s: M - F",gt,batch)
    suffix <- if (batch=="-B1") "" else batch
    selected[[name]] <- paste0(gt,"-",c("M","F"),suffix)
  }
}
for (pair in pair_ids) {
  name <- sprintf("genotype pair %s: mut - ctrl",pair)
  selected[[name]] <- c(paste0("mut-",pair),paste0("ctrl-",pair))
}
pool_pair <- function(a,b) {
  m <- 100*(mc[,a]-mc[,b])
  h <- 100*(hmc[,a]-hmc[,b])
  good <- is.finite(m) & is.finite(h)
  m <- m[good]
  h <- h[good]
  data.frame(a,b,n_genes=sum(good),spearman_dmC_dhmC=cor(m,h,method="spearman"),
    pct_Q4_mC_up_hmC_down=100*mean(m>0 & h<0),pct_Q2_mC_down_hmC_up=100*mean(m<0 & h>0),
    mean_dmC=mean(m),mean_dhmC=mean(h),sd_dmC=sd(m),sd_dhmC=sd(h))
}
contrasts <- bind_rows(lapply(selected,function(v) pool_pair(v[1],v[2])),.id="contrast") %>%
  mutate(kind=if_else(startsWith(contrast,"within"),"null","genotype"),
         imbalance_pp=pct_Q4_mC_up_hmC_down-pct_Q2_mC_down_hmC_up)
print(contrasts %>% select(contrast,kind,n_genes,spearman_dmC_dhmC,imbalance_pp))
write_precise(contrasts,file.path(panel_dir,"pool_contrasts.tsv"))

# 3. Include the pairs that differ in sex or batch as well as genotype.
# This enumeration lists controls first, so between-genotype comparisons
# here use control minus mutant. Pairs share pools and are dependent.
pairs <- combn(samples,2,simplify=FALSE)
all_pairs <- bind_rows(lapply(pairs,function(v) pool_pair(v[1],v[2]))) %>%
  transmute(a,b,kind=case_when(sub("-.*","",a)==sub("-.*","",b) ~ "within genotype",
               sub("^[^-]+-","",a)==sub("^[^-]+-","",b) ~ "genotype, matched sex x batch",
               TRUE ~ "genotype, unmatched"),n=n_genes,rho=spearman_dmC_dhmC,mean_dmC,mean_dhmC)
ranges <- all_pairs %>% group_by(kind) %>% summarise(n_contrasts=n(),minimum=min(rho),
                                         median=median(rho),maximum=max(rho),.groups="drop")
print(ranges)
stopifnot(all(all_pairs$n==nrow(genes)))
write_precise(all_pairs,file.path(panel_dir,"all_pool_pairs.tsv"))
write_precise(ranges,file.path(panel_dir,"pool_pair_ranges.tsv"))
saveRDS(list(source_idx=genes$source_idx,mc=mc,hmc=hmc),file.path(panel_dir,"pool_pair_ranks.rds"))
cat("Saved the original 12 contrasts and all",nrow(all_pairs),"pool pairs in",panel_dir,"\n")
