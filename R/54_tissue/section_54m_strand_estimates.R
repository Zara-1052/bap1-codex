# 54_tissue/section_54m_strand_estimates.R
# Does the higher-scoring strand have a higher fraction retaining C?
# Unit: one dyad with measurements on both strands, within a single run.
# Inputs: 54l chromosome sums and predictor cross-products.
# Outputs: 54_tissue/tables/genomic_strands_{first,first_pair,complete}.tsv.gz
# and genomic_interval_inputs.rds
# Working directory: research/R
# Rscript 54_tissue/section_54m_strand_estimates.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("54_tissue/genomic_pairs.R")
source("45_acquisition/genomic_intervals.R")
tables <- "54_tissue/tables"
terms <- c("n","strong","sum_plus","sum_minus","high","low","dx","higher","lower","ties")
by_chr <- data.table::fread(file.path(tables,"genomic_strands_complete_sums.tsv.gz"),
                            data.table=FALSE,nThread=1L)
moments <- readRDS(file.path(tables,"genomic_moments.rds"))
pilots <- c("SRR16892995","SRR13360092")

# 1. The first WT run gives a direct comparison among dyads
# with at least one reference SD between strand scores. A tie
# contributes to the denominator even if neither strand retains C.
example <- filter(by_chr,run==pilots[1],rule=="either")
print(example[c("chrom","observed","n","strong","higher","lower","ties")])
cat("First WT difference in points:",sum(example$high-example$low)/sum(example$strong),"\n")

# 2. Match each set of sums to the full genome and 19 deletions.
# The rate gap is oriented by the score, whereas the regression
# below uses plus minus reverse on both axes for all measured dyads.
strand_fit <- function(rows) {
  block <- by_chr[rows, ]
  stopifnot(identical(block$chrom,autosomes))
  s <- as.data.frame(jack_totals(block[terms]))
  stopifnot(all(s$higher+s$lower+s$ties==s$strong),min(s$strong,s$n)>0)
  values <- with(s,data.frame(mean_plus=sum_plus/n,mean_minus=sum_minus/n,
    levels=(sum_plus+sum_minus)/2/n,favorable=high/strong,unfavorable=low/strong,
    gap=(high-low)/strong,mean_dx=dx/strong,pct_higher=100*higher/strong,
    pct_lower=100*lower/strong,pct_equal=100*ties/strong))
  total <- Reduce("+",moments[rows])
  contributions <- c(list(total),lapply(moments[rows],function(x) total-x))
  stopifnot(all(vapply(contributions,function(x) x[1,1],0)==s$n))

  # 3. The marginal and adjusted coefficients ask different
  # questions. TM and TH can be highly correlated. Check conditioning
  # before solving each normal equation. Repeat with the shifted word.
  for (model in names(strand_models)) {
    fields <- c("constant",strand_models[[model]])
    slopes <- t(vapply(contributions,function(m) {
      gram <- m[fields,fields]
      if (kappa(gram,exact=TRUE)>=10000) stop(block$run[1]," ",block$rule[1]," ",model)
      solve(gram,m[fields,"difference"])
    },numeric(length(fields))))
    colnames(slopes) <- paste(model,fields,sep="_")
    values <- cbind(values,slopes)
  }
  rownames(values) <- c("full",autosomes)
  interval <- genomic_interval(values)
  names(interval)[1] <- "quantity"
  identity <- block[1,c("run","genotype","material","rep","rule")]
  result <- data.frame(identity,observed=sum(block$observed),dyads=s$n[1],strong=s$strong[1],
      higher=s$higher[1],lower=s$lower[1],ties=s$ties[1],interval,row.names=NULL)
  list(estimates=result,inputs=values)
}

# 4. Keep the first plotted pilots identifiable inside the final
# set. Chromosome intervals condition on these particular libraries.
id <- paste(by_chr$run,by_chr$rule)
groups <- split(seq_len(nrow(by_chr)),factor(id,levels=unique(id)))
results <- lapply(groups,strand_fit)
estimates <- bind_rows(lapply(results,"[[","estimates"))
saveRDS(lapply(results,"[[","inputs"),file.path(tables,"genomic_interval_inputs.rds"))
sets <- list(first=pilots[1],first_pair=pilots,complete=unique(by_chr$run))
for (name in names(sets)) {
  x <- estimates[estimates$run %in% sets[[name]], ]
  write_precise(x,file.path(tables,paste0("genomic_strands_",name,".tsv.gz")))
  cat(name,nrow(x),"estimates and genomic intervals\n")
}
print(estimates %>% filter(rule=="either",quantity %in% c("marginal_TM","gap","shifted_negative")) %>%
  group_by(material,quantity) %>% summarise(low=min(value),average=mean(value),high=max(value),
                                   min_dyads=min(dyads),max_dyads=max(dyads),.groups="drop"))
cat("Saved effect tables in",tables,"\n")
