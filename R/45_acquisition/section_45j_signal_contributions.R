# 45_acquisition/section_45j_signal_contributions.R
# Does the number of windows or the size of their DNA response matter more?
# Unit: a chromatin subset of a normal trajectory in one held-out split.
# Inputs: 45i chromosome sums over chromatin and DNA groups.
# Outputs: 45_acquisition/tables/reach{,_splits,_differences}.tsv.gz
# Working directory: research/R
# Rscript 45_acquisition/section_45j_signal_contributions.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
totals <- readRDS(file.path(tables,"reach_totals.rds"))
fields <- names(totals)[9:ncol(totals)]
event_names <- c("adult_down5","adult_up5","interaction_down5","interaction_up5")
impacts <- c("total_adult","total_interaction","adult_down5","adult_up5","int_trunc_loss","int_trunc_gain")
pairs <- data.frame(target=c("both","both","both","k4_alone","ring_alone","k4"),
                    reference=c("neither","k4_alone","ring_alone","neither","neither","ring"))
data.table::setDTthreads(2)
by_set <- split(totals,paste(totals$model,totals$group,totals$signal))

# 1. Examples of two separate questions. How large is the response in
# this group? How many windows does it include compared to the whole tail?
example <- filter(totals,model=="main",group=="gain20",signal %in% c("both","all"),
                  early==1,late==1) %>%
  group_by(signal) %>% summarise(n=sum(tiles),effect=sum(total_adult)/n,down=sum(adult_down5))
print(example)
cat("Share with both increases",example$n[example$signal=="both"]/example$n[example$signal=="all"],"\n")

# 2. Form estimates using the total counts of windows on each assignment.
# Keep sums from every chromosome so the same chromosome can be omitted
# from the numerator and denominator of a contribution.
population <- function(rows) {
  n <- jack_totals(fill_autosomes(rows,c("tiles","dyads")))
  sums <- jack_totals(fill_autosomes(rows,fields))
  means <- sums / ifelse(n[,1]>0,n[,1],NA_real_)
  count <- sums[1,event_names]
  stopifnot(all(count==round(count)))
  names(count) <- paste0("n_",event_names)
  report <- data.frame(rows[1,c("model","group","signal","early","late")],n_chr=nrow(rows),
      n=n[1,"tiles"],dyads=n[1,"dyads"],as.list(means[1, ]),as.list(count),row.names=NULL)
  list(n=n[,1],mean=means,report=report)
}
folds <- reports <- headers <- list()
for (key in names(by_set)) {
  x <- by_set[[key]]
  by_split <- split(x,paste(x$early,x$late))
  samples <- lapply(by_split,population)
  reports[[key]] <- bind_rows(lapply(samples,"[[","report"))
  if (length(samples)==4L) {
    folds[[key]] <- samples
    sizes <- vapply(samples,function(s) s$n[1],numeric(1))
    headers[[key]] <- data.frame(x[1,c("model","group","signal")],n_min=min(sizes),n_max=max(sizes))
  }
}
split_results <- bind_rows(reports)
write_precise(split_results,file.path(tables,"reach_splits.tsv.gz"))

# 3. A small population can have a large effect. Scale the mean shift by
# the fraction of sites in that group on this assignment. Report its share
# of the signed total only with a stable, non-negligible denominator.
contribution <- function(part,whole,use) {
  share <- part$n/whole$n
  y <- cbind(part$mean,tile_fraction=share)
  for (field in impacts) {
    weighted <- share * part$mean[,field]
    y <- cbind(y,weighted)
    colnames(y)[ncol(y)] <- paste0(field,"_contribution")
    if (field %in% use) {
      y <- cbind(y,weighted/whole$mean[,field])
      colnames(y)[ncol(y)] <- paste0(field,"_fraction")
    }
  }
  y
}
results <- differences <- list()
for (key in names(folds)) {
  header <- headers[[key]]
  ref <- folds[[paste("main",header$group,"all")]]
  keep <- vapply(impacts,function(field) {
    denominator <- unlist(lapply(ref,function(sample) sample$mean[,field]),use.names=FALSE)
    min(abs(denominator))>.005 && all(sign(denominator)==sign(denominator[1]))
  },TRUE)
  ratios <- Map(function(x,y) contribution(x,y,impacts[keep]),folds[[key]],ref)
  results[[key]] <- data.frame(header,fold_interval(ratios),row.names=NULL)
  for (label in pairs$reference[pairs$target==header$signal]) {
    match_key <- paste(header$model,header$group,label)
    if (!match_key %in% names(folds)) next
    gap <- Map(function(a,b) a$mean-b$mean,folds[[key]],folds[[match_key]])
    differences[[paste(key,label)]] <- data.frame(header,comparison=label,fold_interval(gap),row.names=NULL)
  }
}
summary <- bind_rows(results)
print(filter(summary,model=="main",group=="gain20",signal %in% c("all","both","neither"),
             measure %in% c("total_adult","total_interaction","tile_fraction","total_interaction_fraction")))
write_precise(summary,file.path(tables,"reach.tsv.gz"))
write_precise(bind_rows(differences),file.path(tables,"reach_differences.tsv.gz"))
cat("Saved absolute effects, fractions and group differences in",tables,"\n")
