# 57_em/section_57d_pair_intervals.R
# How consistent is the adult strand response across genomic regions and pools?
# Unit: one adult sex and batch pair, averaged over its two P12 screens.
# Inputs: 57c per-sample fits and the same fits omitting each autosome.
# Outputs: 57_em/tables/effects.tsv.gz and omissions.rds
# Working directory: research/R
# Rscript 57_em/section_57d_pair_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/strand_model.R")
records <- readRDS(file.path(em_tables,"strand_fits.rds"))
effects <- c("ctrl","mut","mut_minus_ctrl")
outcomes <- c("strand_T","log_depth_ratio","mean_T","discordance")
stopifnot(identical(names(records),pair_labels))

# 1. Compare the enzyme slope on normal gains for the two screens.
# A pooled interval must count this adult male pair just once.
first <- records$M1
slopes <- lapply(first[c("gain each1 1","gain each1 2")],function(x)
                  vapply(x,function(a) a["full","A","strand_T"],0.0))
print(do.call(rbind,slopes))
print((slopes[[1]]+slopes[[2]])/2)

# 2. Differences across genomic groups compare the same pools. The
# difference of slopes is evaluated again in every chromosome omission.
for (pair in pair_labels) {
  keys <- grep("^gain ",names(records[[pair]]),value=TRUE)
  for (key in keys) for (other in c("stable","loss")) {
    comparison <- sub("^gain ",paste0(other," "),key)
    name <- sub("^gain ",paste0("gain_minus_",other," "),key)
    x <- records[[pair]][[key]]
    y <- records[[pair]][[comparison]]
    stopifnot(identical(names(x),effects),identical(names(y),effects))
    records[[pair]][[name]] <- Map("-",x,y)
  }
}
models <- sort(unique(sub(" [12]$","",names(records[[1]]))),method="radix")

# 3. Carry the pairing through each deletion. For pool uncertainty use
# Student t with three degrees of freedom and the four pair values.
# Also retain each leave-one-pair-out estimate before taking the range.
summarize_model <- function(model) {
  label <- strsplit(model," ",fixed=TRUE)[[1L]]
  tables <- arrays <- list()
  for (effect in effects) {
    per_pair <- lapply(pair_labels,function(pair) {
      data <- records[[pair]]
      x <- data[[paste(model,1)]][[effect]]
      y <- data[[paste(model,2)]][[effect]]
      stopifnot(identical(dimnames(x),list(c("full",autosomes),strand_outputs,outcomes)))
      (x+y)/2
    })
    # Flatten one coefficient at a time in response order.
    z <- array(NA_real_,c(length(outcomes)*length(strand_outputs),4L,20L),
       dimnames=list(NULL,pair_labels,c("full",autosomes)))
    for (i in 1:4) z[,i, ] <- aperm(per_pair[[i]],c(3,2,1))
    avg <- apply(z,c(1,3),mean)
    estimate <- avg[,1]
    genome <- qt(.975,18)*sqrt(18/19*rowSums((avg[,-1]-rowMeans(avg[,-1]))^2))
    pools <- z[, ,1]
    half <- qt(.975,3)*apply(pools,1,sd)/2
    omission <- (rowSums(pools)-pools)/3
    tables[[effect]] <- data.frame(group=label[1],coverage=label[2],effect,
      response=rep(outcomes,times=length(strand_outputs)),term=rep(strand_outputs,each=length(outcomes)),
      value=estimate,genome_lo=estimate-genome,genome_hi=estimate+genome,
      pool_lo=estimate-half,pool_hi=estimate+half,loo_min=apply(omission,1,min),
      loo_max=apply(omission,1,max),negative=rowSums(pools<0),pools,row.names=NULL)
    arrays[[effect]] <- z
  }
  list(tables=bind_rows(tables),arrays=arrays)
}
results <- lapply(models,summarize_model)
estimates <- bind_rows(lapply(results,"[[","tables")) %>%
  mutate(index=row_number()-1L,.before=value)
omissions <- array(NA_real_,c(nrow(estimates),4L,20L),dimnames=list(NULL,pair_labels,c("full",autosomes)))
cursor <- 0L
for (result in results) for (z in result$arrays) {
  omissions[cursor+seq_len(dim(z)[1]), , ] <- z
  cursor <- cursor+dim(z)[1]
}
stopifnot(cursor==nrow(estimates),max(abs(omissions[, ,1]-as.matrix(estimates[pair_labels])))==0)
print(estimates %>% filter(response=="strand_T",term=="A",effect=="mut_minus_ctrl",
             group %in% c("gain","loss","stable","gain_minus_stable"),coverage=="each1") %>%
       select(group,value,genome_lo,genome_hi,pool_lo,pool_hi,negative))
write_precise(estimates,file.path(em_tables,"effects.tsv.gz"))
saveRDS(omissions,file.path(em_tables,"omissions.rds"))
cat(nrow(estimates),"effects and",length(omissions),"pair by genome estimates in",em_tables,"\n")
