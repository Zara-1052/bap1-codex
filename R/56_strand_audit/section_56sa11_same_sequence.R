# 56_strand_audit/section_56sa11_same_sequence.R
# Does balancing the exact written sequence change the genotype contrast?
# Unit: a change in adjusted slope with or without equal 8-mer support in both arms.
# Inputs: 56sa04 weighted word totals and 56sa05 enzyme design.
# Outputs: tables/matching.tsv, word_restrictions.tsv and matched_word_weights.tsv.gz.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa11_same_sequence.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/word_regression.R")
motifs <- readRDS(file.path(strand_tables,"motif_design.rds"))
data <- load_groups()
words <- motifs$words
# 1. Separate changes in support from changes in the design.
# A reverse complement swaps the numbers of C and G, and of A and T.
nt <- Biostrings::letterFrequency(Biostrings::DNAStringSet(words),c("A","C","G","T"))
cg <- nt[,"C"]-nt[,"G"]
at <- nt[,"A"]-nt[,"T"]
clean <- Biostrings::vcountPattern("CG",Biostrings::DNAStringSet(words))==1L & !motifs$risk
x <- cbind(intercept=1,motifs$x)
designs <- list(joint=x,cg_skew=cbind(x,cg),both_skews=cbind(x,cg,at),
                no_extra_CG_or_limited=x,equal_CG=x)
flags <- list(joint=rep(TRUE,4096),cg_skew=rep(TRUE,4096),both_skews=rep(TRUE,4096),
              no_extra_CG_or_limited=clean,equal_CG=cg==0)
write_precise(data.frame(word=words,cg,at,clean,equal_CG=cg==0),
              file.path(strand_tables,"word_restrictions.tsv"))

# 2. Keep the observed response mean of each word in each arm.
# Give both arms the lesser count only for the matched estimate.
# After deleting one chromosome, recalculate both means and weights.
matched_effect <- function(arms,x,allowed,equalize) {
  weights <- lapply(arms,function(a) jack_totals(a$w))
  totals <- lapply(arms,function(a) jack_totals(a$y))
  slope <- function(w,avg) 100*as.vector(solve(crossprod(w*x,x),crossprod(x,w*avg)))[2:5]
  results <- list()
  for (i in 1:20) {
    first <- weights[[1]][i,]
    second <- weights[[2]][i,]
    shared <- pmin(first,second)*allowed
    if (i==1L) {
      support <- data.frame(common_weight=sum(shared),common_motifs=sum(shared>0),
                            orig_first=sum(first),orig_second=sum(second))
      weights0 <- data.frame(word=words,first,second,shared)
    }
    a <- totals[[1]][i,]/replace(first,first==0,1)
    b <- totals[[2]][i,]/replace(second,second==0,1)
    w1 <- if (equalize) shared else first*allowed
    w2 <- if (equalize) shared else second*allowed
    results[[i]] <- slope(w2,b)-slope(w1,a)
  }
  change <- do.call(rbind,results)
  colnames(change) <- features
  list(change=change,support=support,weights=weights0)
}

# 3. The signed difference A minus D1 compares the coefficients
# directly, with the same chromosome omitted for both scores.
rows <- masses <- list()
for (spec in names(designs)) for (kind in c("both","single")) for (weight in c("none","minimum")) {
  pairs <- list()
  for (pair in 1:2) {
    arms <- strand_arms(data[[paste0(pair,"_gain")]],kind)
    fit <- matched_effect(arms,designs[[spec]],flags[[spec]],weight=="minimum")
    pairs[[pair]] <- fit$change
    if (weight=="minimum") masses[[length(masses)+1L]] <- data.frame(measure=kind,spec,pair,fit$weights)
    for (score in features) rows[[length(rows)+1L]] <- data.frame(measure=kind,spec,weight,pair=as.character(pair),
                    score,fit$support,genomic_summary(fit$change[,score]))
  }
  mean <- (pairs[[1]]+pairs[[2]])/2
  mean <- cbind(mean,A_minus_D1=mean[,"A"]-mean[,"D1"])
  for (score in colnames(mean)) rows[[length(rows)+1L]] <- data.frame(measure=kind,spec,weight,pair="mean",
           score,genomic_summary(mean[,score]))
}
results <- bind_rows(rows)
print(filter(results,spec=="joint",pair=="mean",score %in% c("A","A_minus_D1")) %>%
       select(measure,weight,score,estimate,lo,hi))
write_precise(results,file.path(strand_tables,"matching.tsv"))
write_precise(bind_rows(masses),file.path(strand_tables,"matched_word_weights.tsv.gz"))
cat("Saved",nrow(results),"sequence-matching contrasts in",strand_tables,"\n")
