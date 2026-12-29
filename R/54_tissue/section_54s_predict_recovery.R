# 54_tissue/section_54s_predict_recovery.R
# Can a plasmid in other genotypes predict the genomic gap between materials?
# Unit: a reverse-complement pair of mouse 8-mers, weighted by measured dyads.
# Inputs: 53d scores, 54c shared sequence sums, 54k early spike counts,
# 54o mouse strands and 54r held-out fragments.
# Outputs: 54_tissue/review/{context_fits,strand_fits,sixmers,genotype_bins}_*.tsv
# and quartiles.tsv. Two additional block choices are in review/extensions.
# Working directory: research/R
# Rscript 54_tissue/section_54s_predict_recovery.R

suppressPackageStartupMessages(library(dplyr))
source("54_tissue/context_transfer.R")
root <- "54_tissue/review"
dir.create(file.path(root,"extensions"),showWarnings=FALSE)
libraries <- read.delim("54_tissue/tables/gu_roster.tsv")
word <- control_words(readRDS("53_sequence/tables/profiles.rds"))
genotypes <- c("WT","3a1KO","3a2KO","3a1dN")
tags <- c("quarter","heldout","late","final")
specs <- data.frame(k=c(4,6,8,6),mask=c(FALSE,FALSE,FALSE,TRUE))
grid <- review_grid()
mouse <- review_mouse()
stopifnot(identical(libraries$genotype,rep(rep(genotypes,each=2),2)),
          identical(libraries$gsm,c(whole_ids,gu_samples)),all(grid$sequence==word$word8[grid$context_id+1L]))

# 1. At Li sites that remained highly modified even in the cKO,
# use the sorted mutants' plasmid to predict WT sorted minus whole.
# The same oriented six bases can occur in multiple full 8-mers.
later <- sorted_controls("heldout",word)
rates <- control_recovery(later,word,6,"WT")
high <- filter(grid,panel=="constitutive")
whole <- rowMeans(high[whole_ids[1:2]])/high$n
neurons <- rowMeans(high[gu_samples[1:2]])/high$n
gap <- neurons-whole
example <- canonical_pair(word,high$context_id+1L,high$n,gap,rates,FALSE)
print(head(example))
print(predict_context(word,high$context_id+1L,high$n,gap,rates))

# 2. Estimate the correlation and slope and repeat after adjustment for
# the measured mean TET and TET2 scores and their squares. A short
# context may cover more of the genome but has less sequence resolution.
level_estimates <- function(control,g) {
  id <- g$context_id+1L
  n <- g$n
  whole <- rowMeans(g[whole_ids[1:2]])/n
  sorted <- rowMeans(g[gu_samples[1:2]])/n
  outcomes <- list(whole=whole,sorted=sorted,gap=sorted-whole)
  bind_rows(lapply(seq_len(nrow(specs)),function(j) {
    r <- control_recovery(control,word,specs$k[j],"WT",specs$mask[j])
    bind_rows(lapply(names(outcomes),function(key)
      data.frame(panel=g$panel[1],specs[j, ],quantity=key,
           predict_context(word,id,n,outcomes[[key]],r),row.names=NULL)))
  }))
}

# 3. For each run exclude that genotype's plasmid data. Oriented
# strand slopes use no intercept, as in a data set containing both
# signs for each observation. A nearby reverse complement changes sign.
strand_estimates <- function(control,library) {
  rows <- mouse[mouse$run==library$run, ]
  y <- (rows$plus-rows$minus)/rows$n
  bind_rows(lapply(seq_len(nrow(specs)),function(j) {
    r <- control_recovery(control,word,specs$k[j],library$genotype,specs$mask[j])
    data.frame(run=library$run,geno=library$genotype,material=library$material,specs[j, ],
      predict_context(word,rows$context_id+1L,rows$n,y,r,TRUE),row.names=NULL)
  }))
}

# 4. For levels, average plasmid strand rates equally. Use a single
# orientation per pair of six-base contexts, and pool the mouse sums
# before dividing by their collective site count.
family <- pmin(word$word6,word$word6[word$rc])
six_base_means <- function(control,g) {
  r <- control_recovery(control,word,6,"WT")
  i <- g$context_id+1L
  x <- data.frame(word=family[i],sites=g$n,whole_sum=rowMeans(g[whole_ids[1:2]]),
       sorted_sum=rowMeans(g[gu_samples[1:2]]),puc=(r[i]+r[word$rc[i]])/2,TM=word$TM[i])
  x %>% group_by(word) %>% summarise(n=sum(sites),whole=sum(whole_sum)/n,sorted=sum(sorted_sum)/n,
      puc=first(puc),TM=first(TM),gap=sorted-whole,panel=g$panel[1],.groups="drop")
}

# 5. A WT versus knockout contrast holds out both tested genotypes.
# Rank distinct supported six-base pairs, then attach the quartile
# to every represented mouse 8-mer. Include missing families explicitly.
recovery_quartiles <- function(control,geno) {
  r <- control_recovery(control,word,6,c("WT",geno))
  z <- data.frame(six=family,recovery=(r+r[word$rc])/2)
  supported <- z %>% filter(is.finite(recovery)) %>% distinct(six,.keep_all=TRUE)
  cutpoints <- quantile(supported$recovery,seq(0,1,.25),names=FALSE,type=7)
  stopifnot(!anyDuplicated(cutpoints))
  supported$quartile <- cut(supported$recovery,cutpoints,include.lowest=TRUE,right=TRUE,labels=FALSE)
  data.frame(geno,supported)
}
contrast_bins <- function(g,ranked) {
  id <- g$context_id+1L
  label <- family[id]
  k <- match(label,ranked$six)
  q <- ranked$quartile[k]
  geno <- unique(ranked$geno)
  j <- match(geno,genotypes)
  sets <- list(all=rep(TRUE,length(q)),supported=!is.na(q),missing=is.na(q))
  for (tier in 1:4) sets[[paste0("Q",tier)]] <- !is.na(q) & q==tier
  materials <- list(whole=whole_ids,sorted=gu_samples)
  rows <- list()
  for (bin in names(sets)) {
    use <- sets[[bin]]
    weights <- g$n[use]
    stopifnot(sum(weights)>0)
    spike <- weighted.mean(ranked$recovery[k[use]],weights)
    for (material in names(materials)) {
      sample_means <- colSums(g[use,materials[[material]]])/sum(weights)
      wt <- sample_means[1:2]
      ko <- sample_means[(2*j-1):(2*j)]
      pairs <- outer(ko,wt,"-")
      rows[[paste(bin,material)]] <- data.frame(panel=g$panel[1],geno,material,bin,n=sum(weights),
        six=length(unique(label[use])),spike,wt=mean(wt),ko=mean(ko),delta=mean(ko)-mean(wt),
        pair_min=min(pairs),pair_max=max(pairs))
    }
  }
  bind_rows(rows)
}

# 6. The review compared the first two and held-out blocks.
# Keep the two alternative 54j control definitions separate from them.
all_ranks <- list()
panels <- split(grid,grid$panel)
for (tag in tags) {
  control <- sorted_controls(tag,word)
  out <- if (tag %in% c("quarter","heldout")) root else file.path(root,"extensions")
  contexts <- bind_rows(lapply(panels,function(g) level_estimates(control,g)))
  strands <- bind_rows(lapply(seq_len(nrow(libraries)),function(i) strand_estimates(control,libraries[i, ])))
  curves <- bind_rows(lapply(panels,function(g) six_base_means(control,g)))
  ranks <- bind_rows(lapply(genotypes[-1],function(g) recovery_quartiles(control,g)))
  all_ranks[[tag]] <- data.frame(tag,ranks)
  bins <- bind_rows(lapply(panels,function(g)
    bind_rows(lapply(split(ranks,ranks$geno),function(r) contrast_bins(g,r)))))
  print(contexts %>% filter(quantity=="gap",k==6,!mask,panel %in% c("constitutive","low","all")))
  print(strands %>% filter(k==6,!mask) %>% group_by(material) %>%
          summarise(low=min(10*b),high=max(10*b),.groups="drop"))
  write_precise(contexts,file.path(out,paste0("context_fits_",tag,".tsv")))
  write_precise(strands,file.path(out,paste0("strand_fits_",tag,".tsv")))
  write_precise(curves,file.path(out,paste0("sixmers_",tag,".tsv")))
  write_precise(bins,file.path(out,paste0("genotype_bins_",tag,".tsv")))
  cat(tag,nrow(bins),"genotype comparisons in",out,"\n")
}
write_precise(bind_rows(all_ranks),file.path(root,"quartiles.tsv"))
