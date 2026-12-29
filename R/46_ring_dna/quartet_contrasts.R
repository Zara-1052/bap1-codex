# 46_ring_dna/quartet_contrasts.R
# Four site sets ordered as high/other activity within RING1B gain, then
# high/other within RING1B below cutoff. H2AK119ub gain is fixed for all.
source("46_ring_dna/pool_effects.R")
quartet_matrix <- rbind(both_active=c(1,0,0,0),both_other=c(0,1,0,0),
  ub_active=c(0,0,1,0),ub_other=c(0,0,0,1),ac_gap_both=c(1,-1,0,0),
  ac_gap_ub=c(0,0,1,-1),difference=c(1,-1,-1,1),ring_active=c(1,0,-1,0),ring_other=c(0,1,0,-1))

# AUC here is a percentage. Round to six decimal places, assigning half
# credit to tied pairs. Compare with 50% when there is no ordering.
activity_auc <- function(a,b) {
  n <- nrow(a)
  m <- nrow(b)
  ranks <- apply(round(rbind(a,b)*1e6),2,rank,ties.method="average")
  100*(colSums(ranks[seq_len(n),,drop=FALSE])-n*(n+1)/2)/(n*m)
}
group_scores <- function(y,groups,metric) {
  if (metric=="AUC") {
    score <- function(i,j) activity_auc(y[groups[[i]],,drop=FALSE],y[groups[[j]],,drop=FALSE])
    return(rbind(score(1,2),rep(50,ncol(y)),score(3,4),rep(50,ncol(y))))
  }
  do.call(rbind,lapply(groups,function(i) {
    values <- y[i,,drop=FALSE]
    if (metric=="mean") return(colMeans(values))
    if (startsWith(metric,"q")) return(apply(values,2,quantile,
        probs=as.numeric(sub("q","",metric))/100,names=FALSE))
    limit <- as.numeric(sub("above","",metric))
    100*colMeans(values>limit)
  }))
}

# For means the full-sample and omitted totals can be computed together.
# AUC requires reranking after each omission. Other descriptors get no
# chromosome interval in the historical analysis.
quartet_effects <- function(y,groups,metric,chromosome,pools) {
  transform <- quartet_matrix
  if (metric=="AUC") transform <- transform[c("ac_gap_both","ac_gap_ub","difference"), ]
  values <- transform %*% group_scores(y,groups,metric)
  pool_rows <- function(mat) do.call(rbind,lapply(seq_len(nrow(mat)),function(i) pool_matrix(mat[i, ],pools)))
  means <- pool_rows(values)
  labels <- data.frame(group=rep(rownames(transform),each=3L),mark=dna_marks)
  result <- list(header=labels,means=means)
  if (!metric %in% c("mean","AUC") ||
      any(vapply(groups,function(i) length(unique(chromosome[i]))<2L,TRUE))) return(result)
  if (metric=="mean") {
    jk <- lapply(groups,function(i) omit_chromosome(chromosome[i],y[i,,drop=FALSE]))
    measures <- lapply(1:20,function(j) transform %*% do.call(rbind,lapply(jk,function(x) x[j, ])))
  } else {
    measures <- c(list(values),lapply(autosomes,function(chr) {
      kept <- lapply(groups,function(i) i[chromosome[i]!=chr])
      transform %*% group_scores(y,kept,"AUC")
    }))
  }
  assays <- lapply(measures,function(m) {
    v <- pool_rows(m)
    a <- rowMeans(v[,1:4])
    b <- rowMeans(v[,5:8])
    c <- rowMeans(v[,9:12])
    d <- rowMeans(v[,13:16])
    cbind(P12=b-a,adult=d-c,age_interaction=(d-c)-(b-a),adult_ctrl=c,adult_mut=d)
  })
  for (field in colnames(assays[[1]])) {
    outcomes <- t(vapply(assays,function(m) m[,field],numeric(nrow(labels))))
    colnames(outcomes) <- paste(labels$group,labels$mark)
    interval <- genomic_interval(outcomes)
    labels[[paste0(field,"_genomic")]] <- interval$value
    labels[[paste0(field,"_chr_lo")]] <- interval$lo
    labels[[paste0(field,"_chr_hi")]] <- interval$hi
  }
  result$header <- labels
  result
}
fit_quartets <- function(records,pools) {
  header <- dplyr::bind_rows(lapply(records,"[[","header"))
  matrix <- do.call(rbind,lapply(records,"[[","means"))
  estimates <- age_comparisons(t(matrix),pools)
  for (name in c("adult","P12","age_interaction")) {
    genome <- header[[paste0(name,"_genomic")]]
    stopifnot(max(abs(estimates[[name]]-genome),na.rm=TRUE)<1e-6)
  }
  data.frame(header,estimates,matrix,check.names=FALSE,row.names=NULL)
}
