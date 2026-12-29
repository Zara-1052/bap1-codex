# 54_tissue/section_54q_summit_contrasts.R
# Are Dnmt3a losses at RING1B gains robust to requiring both P21 materials?
# Unit: a measured summit, first averaged over sites, then equally across peaks.
# Inputs: 54p Gu means and four P12-only assignments.
# Outputs: 54_tissue/review/{summit_effects.tsv,summit_precision.tsv,
# summit_omissions.rds} and historical/first_contrasts.tsv
# Working directory: research/R
# Rscript 54_tissue/section_54q_summit_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("54_tissue/tissue_dyads.R")
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
root <- "54_tissue/review"
observed <- data.table::fread(file.path(root,"summits.tsv.gz"),data.table=FALSE,nThread=1L)
splits <- paste0("early_only_",c("11","12","21","22"))
measures <- c("WT","a1","a2","dN")
stopifnot(!anyDuplicated(observed[c("i","support")]))
print(xtabs(~support+panel,observed))

# 1. For example, among early-only RING1B gains in the first split,
# require the four Li and sixteen Gu libraries before averaging. The
# WT level is a percentage. Each perturbation is mutant minus WT.
trial <- filter(observed,panel=="ring",support=="joint_Li",ring_direction=="gain",early_only_11)
trial_values <- colMeans(trial[gu_samples])
print(trial_values)
print(outer(trial_values[3:4],trial_values[1:2],"-"))

# The original literal lookup identified no early-only sites. Show
# separately why it could not supply that contrast at either support.
first <- data.table::fread(file.path(root,"historical/first_lookup.tsv.gz"),data.table=FALSE)
absence <- bind_rows(lapply(splits,function(split) {
  data.frame(split,early_only=sum(first[[split]]),gain=sum(first$ring_direction=="gain" & first[[split]]),
             other=sum(first$ring_direction=="other" & first[[split]]),effect=NA_real_)
}))
print(absence)
write_precise(absence,file.path(root,"historical/first_contrasts.tsv"))

# 2. Omit one chromosome at a time. Reuse these totals to avoid
# 19 separate joins. A chromosome with no observations contributes zero.
summit_averages <- function(x,columns) {
  stopifnot(nrow(x)>0,!anyNA(x[columns]))
  groups <- rowsum(cbind(n=1,as.matrix(x[columns])),x$chrom)
  totals <- matrix(0,19,ncol(groups),dimnames=list(autosomes,colnames(groups)))
  totals[rownames(groups), ] <- groups
  summary <- jack_totals(totals)
  stopifnot(all(summary[,1]>0))
  summary[,-1]/summary[,1]
}

# 3. Average over four assignments before taking the chromosome interval.
# For WT, report the range of two library means. For each knockout
# report the full range over four possible library pairs.
compare_panel <- function(x,material) {
  support <- unique(x$support)
  panel <- unique(x$panel)
  libraries <- if (material=="sorted") gu_samples else whole_ids
  early <- endsWith(support,"_Li")
  state <- if (early) "early_only" else "all"
  choices <- if (early) splits else "all"
  groups <- counts <- list()
  for (label in c("gain","other")) {
    y <- x[x$ring_direction==label, ]
    subsets <- lapply(choices,function(split) if (split=="all") y else y[y[[split]], ])
    counts[[label]] <- vapply(subsets,nrow,0L)
    groups[[label]] <- Reduce("+",lapply(subsets,summit_averages,libraries))/length(subsets)
  }
  groups$gain_minus_other <- groups$gain-groups$other
  tables <- lapply(names(groups),function(label) {
    m <- groups[[label]]
    base <- m[,1:2]
    differences <- cbind(WT=rowMeans(base),a1=rowMeans(m[,3:4])-rowMeans(base),
                         a2=rowMeans(m[,5:6])-rowMeans(base),dN=rowMeans(m[,7:8])-rowMeans(base))
    estimate <- genomic_interval(differences)
    pair_ranges <- t(vapply(seq_along(measures),function(j) {
      a <- m[1,(2L*j-1L):(2L*j)]
      if (j==1) range(a) else range(outer(a,base[1, ],"-"))
    },numeric(2)))
    data.frame(support,panel,state,group=label,material,estimate,
         n_gain_min=min(counts$gain),n_gain_max=max(counts$gain),
         n_other_min=min(counts$other),n_other_max=max(counts$other),
         pair_min=pair_ranges[,1],pair_max=pair_ranges[,2])
  })
  list(effects=bind_rows(tables),values=groups)
}
run_contrasts <- function(input) {
  results <- list()
  for (support in unique(input$support)) {
    panels <- if (endsWith(support,"_Li")) "ring" else c("ring","ub")
    materials <- if (startsWith(support,"joint")) c("sorted","whole") else "sorted"
    for (panel in panels) {
      x <- input[input$support==support & input$panel==panel, ]
      if (panel=="ub") stopifnot(all(x$ub_direction=="gain"))
      for (material in materials) {
        results[[paste(support,panel,material)]] <- compare_panel(x,material)
      }
    }
  }
  list(effects=bind_rows(lapply(results,"[[","effects")),values=lapply(results,"[[","values"))
}
full <- run_contrasts(observed)
print(full$effects %>% filter(support=="joint_Li",group=="gain") %>%
       select(material,measure,n_gain_min,n_gain_max,value,lo,hi))
saveRDS(full$values,file.path(root,"summit_omissions.rds"))
write_precise(full$effects,file.path(root,"summit_effects.tsv"))

# 4. The review read back ten significant digits of the summit means.
# Preserve that storage boundary separately and quantify its influence.
text_input <- observed
for (k in c(gu_samples,whole_ids)) {
  kept <- !is.na(observed[[k]])
  text_input[[k]][kept] <- as.numeric(sprintf("%.10g",observed[[k]][kept]))
}
text_effects <- run_contrasts(text_input)$effects
changed <- full$effects %>% mutate(printed_value=text_effects$value,printed_lo=text_effects$lo,
   printed_hi=text_effects$hi,change=value-printed_value,sign_change=sign(value)!=sign(printed_value),
   interval_change=(lo>0)!=(printed_lo>0) | (hi<0)!=(printed_hi<0))
write_precise(changed,file.path(root,"summit_precision.tsv"))
cat(nrow(changed),"effects,",sum(changed$sign_change),"sign changes and",sum(changed$interval_change),
    "interval changes. Saved in",root,"\n")
