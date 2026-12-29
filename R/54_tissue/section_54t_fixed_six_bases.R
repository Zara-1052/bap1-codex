# 54_tissue/section_54t_fixed_six_bases.R
# Does plasmid recovery still predict the genomic gap within one central six-mer?
# Unit: an oriented 8-mer mean in a six-base family with at least two 8-mers.
# Inputs: the Gu spike, genomic and tissue measurements used in 54s.
# Outputs: 54_tissue/review/{within,within_words,family_omissions}_*.tsv
# or .tsv.gz and the corresponding alternative panels in review/extensions.
# Working directory: research/R
# Rscript 54_tissue/section_54t_fixed_six_bases.R

suppressPackageStartupMessages(library(dplyr))
source("54_tissue/context_transfer.R")
root <- "54_tissue/review"
libraries <- read.delim("54_tissue/tables/gu_roster.tsv")
word <- control_words(readRDS("53_sequence/tables/profiles.rds"))
tags <- c("quarter","heldout","late","final")
grid <- review_grid()
panels <- split(grid,grid$panel)
mouse <- review_mouse()

# 1. Pair reverse complements in a consistent orientation within the
# shorter word. Remove a family with only one possible comparison
# point. Weighted centering holds the six inner bases fixed.
center_words <- function(d) {
  d %>% group_by(six) %>% filter(n()>=2) %>%
    mutate(spike_center=spike-weighted.mean(spike,weight),
           genome_center=genome-weighted.mean(genome,weight)) %>% ungroup() %>% select(-id)
}
held <- sorted_controls("heldout",word)
puc <- control_recovery(held,word,8,"WT")
high <- panels$constitutive
gap <- (rowMeans(high[gu_samples[1:2]])-rowMeans(high[whole_ids[1:2]]))/high$n
all_words <- canonical_pair(word,high$context_id+1L,high$n,gap,puc,FALSE,inner=TRUE)
eligible <- center_words(all_words)
print(head(eligible,8))
print(anti_join(all_words,eligible,by="eight") %>% head(6))

# 2. Compare the weighted deviations. Examine the covariance within
# each family, and omit one family in turn. These limits measure how
# much the conclusion depends on individual contexts.
within_family <- function(meta,ids,n,y,rates,strand) {
  observed <- canonical_pair(word,ids,n,y,rates,strand,inner=TRUE)
  d <- center_words(observed)
  terms <- d %>% group_by(six) %>% summarise(xx=sum(weight*spike_center^2),
         xy=sum(weight*spike_center*genome_center),yy=sum(weight*genome_center^2),.groups="drop")
  xx <- sum(terms$xx)
  xy <- sum(terms$xy)
  yy <- sum(terms$yy)
  omit <- (xy-terms$xy)/(xx-terms$xx)
  stopifnot(nrow(terms)>1L,all(is.finite(omit)),xx>0,yy>0)
  result <- data.frame(meta,sites=sum(d$weight),n8=nrow(d),n6=nrow(terms),
             b=xy/xx,r=xy/sqrt(xx*yy),min_omit=min(omit),max_omit=max(omit),positive_cov=sum(terms$xy>0))
  list(result=result,detail=data.frame(d,meta,row.names=NULL),
       omissions=data.frame(terms,meta,without=omit,row.names=NULL))
}

# 3. The WT level test uses mutant controls only. A strand test
# holds out the tested genotype and removes self-complementary six-mers,
# which provide no preferred orientation.
for (tag in tags) {
  control <- sorted_controls(tag,word)
  out <- if (tag %in% c("quarter","heldout")) root else file.path(root,"extensions")
  results <- list()
  for (mask in c(FALSE,TRUE)) {
    rates <- control_recovery(control,word,8,"WT",mask)
    for (panel in names(panels)) {
      g <- panels[[panel]]
      whole <- rowMeans(g[whole_ids[1:2]])/g$n
      sorted <- rowMeans(g[gu_samples[1:2]])/g$n
      series <- list(whole=whole,sorted=sorted,gap=sorted-whole)
      for (label in names(series)) {
        meta <- data.frame(panel,measurement=label,mask,geno="WT",run="mean")
        results[[paste(panel,label,mask)]] <- within_family(meta,g$context_id+1L,g$n,series[[label]],rates,FALSE)
      }
    }
    for (i in seq_len(nrow(libraries))) {
      library <- libraries[i, ]
      g <- mouse[mouse$run==library$run, ]
      rates <- control_recovery(control,word,8,library$genotype,mask)
      y <- (g$plus-g$minus)/g$n
      meta <- data.frame(panel="strand",measurement=library$material,mask,geno=library$genotype,run=library$run)
      results[[paste(library$run,mask)]] <- within_family(meta,g$context_id+1L,g$n,y,rates,TRUE)
    }
  }
  extract <- function(name) bind_rows(lapply(results,"[[",name))
  table <- extract("result")
  print(table %>% filter(panel %in% c("constitutive","low"),!mask,measurement=="gap"))
  write_precise(table,file.path(out,paste0("within_",tag,".tsv")))
  write_precise(extract("detail"),file.path(out,paste0("within_words_",tag,".tsv.gz")))
  write_precise(extract("omissions"),file.path(out,paste0("family_omissions_",tag,".tsv.gz")))
  cat(tag,nrow(table),"within-family estimates in",out,"\n")
}
