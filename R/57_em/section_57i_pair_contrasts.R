# 57_em/section_57i_pair_contrasts.R
# Are the changes in gap and mean separable within matched adult pools?
# Unit: an adult pair after averaging the two P12 screens.
# Inputs: 57h side-specific estimates, numerators and chromosome omissions, 57d effects.
# Outputs: 57_em/tables/{sides,side_slopes}.tsv.gz with matching *_omissions.rds.
# Working directory: research/R
# Rscript 57_em/section_57i_pair_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/oriented_dyads.R")
measurements <- readRDS(file.path(em_tables,"side_measurements.rds"))
prior <- read.delim(file.path(em_tables,"effects.tsv.gz"))

# 1. The same male pools occur under screens 12 and 22. Keep them
# together both in the full estimate and in each chromosome omission.
target <- "M1 gain strong all3"
early1 <- measurements[["12"]][[target]]$values
early2 <- measurements[["22"]][[target]]$values
fields <- c("high_change","low_change","gap_change","mean_change")
print(rbind(P12_1=early1[1,fields],P12_2=early2[1,fields],average=(early1[1,fields]+early2[1,fields])/2))

# 2. Within each pair take differences between regions evaluated with
# exactly the same assignment. The "all" measurements also supply
# forward-minus-reverse slopes measured without a sequence cutoff.
by_assignment <- function(pair,early) {
  screen <- paste0(early,3L-as.integer(substr(pair,2,2)))
  selected <- measurements[[screen]]
  labels <- names(selected)[startsWith(names(selected),paste0(pair," "))]
  values <- slopes <- list()
  for (label in labels) {
    key <- sub("^[^ ]+ ","",label)
    values[[key]] <- selected[[label]]$values
    fit <- selected[[label]]$fit
    if (is.null(fit)) next
    for (effect in dimnames(fit)[[3]]) {
      name <- sub(" all ",paste0(" ",effect," "),key)
      slopes[[name]] <- fit[,,effect]
    }
  }
  list(sides=values,side_slopes=slopes)
}
difference <- function(values) {
  actual <- names(values)
  for (pair in em_comparisons) {
    for (a in actual[startsWith(actual,paste0(pair[1]," "))]) {
      b <- sub(paste0("^",pair[1]," "),paste0(pair[2]," "),a)
      if (!b %in% actual) next
      key <- sub(paste0("^",pair[1]),paste(pair,collapse="_minus_"),a)
      values[[key]] <- values[[a]]-values[[b]]
    }
  }
  values
}
pairs <- setNames(lapply(pair_labels,function(pair) {
  first <- lapply(by_assignment(pair,1),difference)
  second <- lapply(by_assignment(pair,2),difference)
  Map(function(x,y) {
    common <- intersect(names(x),names(y))
    Map(function(a,b) (a+b)/2,x[common],y[common])
  },first,second)
}),pair_labels)

# 3. The chromosome interval refits all four comparisons on each
# genomic deletion. The pool interval uses four paired differences only.
# Preserve an explicit mapping to rows of the stored omission array.
combine_pairs <- function(outcome) {
  records <- lapply(pairs,"[[",outcome)
  labels <- sort(Reduce(intersect,lapply(records,names)),method="radix")
  summaries <- omissions <- list()
  for (label in labels) {
    parts <- strsplit(label," ",fixed=TRUE)[[1]]
    result <- lapply(records,"[[",label)
    g <- genomic_interval(Reduce("+",result)/4)
    points <- vapply(result,function(x) x[1,],numeric(nrow(g)))
    half <- qt(.975,3)*apply(points,1,sd)/2
    summaries[[label]] <- data.frame(group=parts[1],method=parts[2],rule=parts[3],
       measure=g$measure,estimate=g$value,chr_lo=g$lo,chr_hi=g$hi,pool_lo=g$value-half,
       pool_hi=g$value+half,points,row.names=NULL)
    omissions[[label]] <- aperm(simplify2array(result),c(2,3,1))
  }
  table <- bind_rows(summaries) %>% mutate(row=row_number()-1L,.before=estimate)
  array <- array(NA_real_,c(nrow(table),4,20),dimnames=list(NULL,pair_labels,c("full",autosomes)))
  at <- 0L
  for (x in omissions) {
    array[at+seq_len(dim(x)[1]),,] <- x
    at <- at+dim(x)[1]
  }
  stopifnot(at==nrow(table),all(array[,,1]==as.matrix(table[pair_labels])))
  write_precise(table,file.path(em_tables,paste0(outcome,".tsv.gz")))
  saveRDS(array,file.path(em_tables,paste0(outcome,"_omissions.rds")))
  cat(nrow(table),outcome,"estimates in",em_tables,"\n")
  table
}
side <- combine_pairs("sides")
slope <- combine_pairs("side_slopes")
print(side %>% filter(group %in% c("gain","gain_KR","gain_Aclow","gain_KR_minus_gain_Aclow","loss"),
               method=="strong",rule=="all3",measure %in% fields) %>%
       select(group,measure,estimate,pool_lo,pool_hi))

# 4. On matching support the change in the fitted A coefficient must
# also equal the difference between two separately fitted slopes.
common <- inner_join(
  filter(slope,method=="difference",measure=="A"),
  filter(prior,effect=="mut_minus_ctrl",term=="A",response=="strand_T"),
  by=c("group","rule"="coverage"),relationship="one-to-one")
stopifnot(nrow(common)>0,max(abs(common$estimate-common$value))<1e-8)
cat(nrow(common),"slopes agree across the two calculations\n")
