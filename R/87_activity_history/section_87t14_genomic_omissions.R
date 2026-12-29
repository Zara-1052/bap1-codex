# 87_activity_history/section_87t14_genomic_omissions.R
# Does a single chromosome account for the Frank-minus-Zhao contrast?
# Unit: one omitted chromosome, 10 Mb block or named region in the weighted atlas.
# Inputs: 87t02 count matrix, 87t06 weights, 87t07 estimates, lab Cre intervals.
# Outputs: tables/history_jackknife.tsv, history_jackknife_summary.tsv, block_drops.tsv,
#          omitted_regions.tsv and combined_intervals.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t14_genomic_omissions.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/history_ratios.R")
source("87_activity_history/resample_history.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
blacklist <- read.delim(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"),
                        header=FALSE,col.names=c("chrom","start","end","name"))
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
sites <- load_history("matrix")
groups <- load_history("history_groups")
frank <- history_pair(groups,"Frank")
zhao <- history_pair(groups,"Zhao")
include <- rowSums(frank+zhao)>0
positions <- sites[include,c("chrom","center","source_index")]
n <- as.matrix(sites[include,samples$sample])
weights <- list(Frank=frank[include,],Zhao=zhao[include,])

# 1. Restrict the matched sites without refitting the weights. Each
# arm still has unit weight in each tail after every deletion.
after_omission <- function(keep) {
  ratios <- sapply(weights,function(w) {
    within <- apply(w*keep,2,scale_group)
    pair_estimate(n,within)
  })
  values <- cbind(ratios,direct=ratios[,"Frank"]-ratios[,"Zhao"])
  fit <- repeat_effects(values,samples,TRUE)
  data.frame(arm=colnames(values),P12=fit[,1],adult=fit[,2],adult_minus_P12=fit[,3])
}
whole <- after_omission(rep(TRUE,nrow(n)))
print(whole)
autosomes <- paste0("chr",1:19)
jack <- bind_rows(lapply(autosomes,function(ch)
    data.frame(dropped=ch,after_omission(positions$chrom!=ch))))
adult <- jack %>% select(dropped,arm,adult) %>% tidyr::pivot_wider(names_from=arm,values_from=adult)
cat("Adult correlation of Frank and Zhao estimates across omissions",cor(adult$Frank,adult$Zhao),"\n")

# 2. Inspect the strongest chromosome and its contribution to the
# spread of the other 18 deletion estimates. This diagnostic removes
# one jackknife estimate, without recentering the genomic population.
terms <- c("P12","adult","adult_minus_P12")
summaries <- list()
for (arm_name in whole$arm) for (term in terms) {
  y <- jack[jack$arm==arm_name,term]
  influence <- (length(y)-1)*(mean(y)-y)
  i <- which.max(abs(influence))
  summaries[[length(summaries)+1L]] <- data.frame(arm=arm_name,term,
    full=whole[whole$arm==arm_name,term],jk_se=jackknife_se(y),drop_min=min(y),drop_max=max(y),
    most_influential=autosomes[i],influence=influence[i],jk_se_without_most_influential=jackknife_se(y[-i]))
}

# 3. A finer grid keeps the sampling unit local. Follow the simple
# equal-block jackknife even though the number of sites varies.
tile <- with(positions,paste(chrom,center%/%10000000L,sep=":"))
blocks <- sort(unique(tile),method="radix")
drops <- bind_rows(lapply(blocks,function(b) {
  effect <- after_omission(tile!=b)
  data.frame(block=b,n_dropped=sum(tile==b),effect[effect$arm=="direct",terms])
}))
for (term in terms) {
  y <- drops[[term]]
  summaries[[length(summaries)+1L]] <- data.frame(arm="direct",term,
    full=whole[whole$arm=="direct",term],jk_se=jackknife_se(y),drop_min=min(y),drop_max=max(y),
    most_influential=paste0("10Mb blocks n=",length(y)))
}
summary <- bind_rows(summaries)
print(summary)

# 4. Test the three historical Cre intervals with 10 kb padding.
# Compare them with the more extensive deletions of chr6 or chr8.
cre <- rep(FALSE,nrow(positions))
for (i in seq_len(nrow(blacklist))) {
  r <- blacklist[i,]
  cre <- cre | with(positions,chrom==r$chrom & center>=r$start-10000 & center<r$end+10000)
}
omit <- list(all=rep(FALSE,nrow(positions)),Cre=cre,chr6=positions$chrom=="chr6",chr8=positions$chrom=="chr8")
regions <- bind_rows(lapply(omit,function(exclude) {
  effect <- after_omission(!exclude)
  mass <- colSums(cbind(weights$Frank,weights$Zhao)[exclude,,drop=FALSE])
  data.frame(n_excluded=sum(exclude),Frank_high=mass[1],Frank_low=mass[2],
      Zhao_high=mass[3],Zhao_low=mass[4],effect[effect$arm=="direct",terms],row.names=NULL)
}),.id="region")
print(regions)

# 5. Reproduce both approximate combined intervals. The second one
# transfers the *fragment* jackknife SE to the track Welch estimate.
# Shared counting noise can enter twice, and fitted weights stay fixed.
fit <- read.delim(file.path(history_tables,"effects.tsv"))
track <- read.delim(file.path(history_tables,"track_effects.tsv"))
pick_adult <- function(x) x %>%
   filter(analysis=="history_all_measured_Frank_minus_Zhao",estimator=="RoM",term=="adult") %>%
   select(delta,se,df,lo,hi)
genomic_se <- summary$jk_se[summary$arm=="direct" & summary$term=="adult" & !is.na(summary$influence)]
intervals <- bind_rows(fragments=pick_adult(filter(fit,filter=="unique",adjust=="collection")),
                     tracks=pick_adult(filter(track,adjust=="unadjusted")),.id="input") %>%
    mutate(genomic_se=genomic_se,combined_se=sqrt(se^2+genomic_se^2),
           inflation=combined_se/se,combined_lo=delta-qt(.975,df)*combined_se,
           combined_hi=delta+qt(.975,df)*combined_se)
print(intervals)
write_precise(jack,file.path(history_tables,"history_jackknife.tsv"))
write_precise(summary,file.path(history_tables,"history_jackknife_summary.tsv"))
write_precise(drops,file.path(history_tables,"block_drops.tsv"))
write_precise(regions,file.path(history_tables,"omitted_regions.tsv"))
write_precise(intervals,file.path(history_tables,"combined_intervals.tsv"))
cat(length(blocks),"occupied blocks and",length(autosomes),"autosomes in",history_tables,"\n")
