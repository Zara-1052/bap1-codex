# 85_window_prediction/section_85h_tied_cutoffs.R
# Can ordering tied forecasts change a reported extreme fifth?
# Unit: a scored window at a lower or upper fifth boundary.
# Inputs: 85d held predictions and 85e selected site IDs.
# Outputs: 85_window_prediction/tables/{tied_windows,tied_bounds}.tsv
# Working directory: research/R
# Rscript 85_window_prediction/section_85h_tied_cutoffs.R

suppressPackageStartupMessages(library(dplyr))
source("85_window_prediction/score_windows.R")
folder <- Sys.getenv("BAP1_WINDOW_FITS",window_fits)
flags <- read.delim(file.path(window_tables,"tails_tied.tsv"))
tails <- readRDS(file.path(window_tables,"tail_sites.rds"))
ambiguous <- filter(flags,low_tie | high_tie)
print(ambiguous)

# 1. This extra diagnostic asks how much could change if two identical
# forecasts exchanged positions. Keep the tail size fixed. Membership
# away from the boundary cannot change.
inspect_boundary <- function(info,side) {
  x <- held_cohort(info$screen,info$test_sex,info$outcome,folder)
  if (info$population %in% c("U","U_neither")) x <- x[x$Ub_hi, ]
  if (info$population %in% c("neither","U_neither")) x <- x[x$arm=="other", ]
  id <- with(info,paste(screen,test_sex,outcome,population,model))
  included <- x$site %in% tails[[id]][[side]]
  p <- x[[info$model]]
  limit <- if (side=="low") max(p[included]) else min(p[included])
  at <- p==limit
  fixed <- included & !at
  take <- sum(included & at)
  stopifnot(take>0,take<sum(at),sum(included)==nrow(x)%/%5L)
  # The minimum and maximum use different choices within the tie.
  # These are bounds on a descriptive mean, not confidence limits.
  selected <- sort(x$response[at])
  lower <- c(x$response[fixed],head(selected,take))
  upper <- c(x$response[fixed],tail(selected,take))
  count <- function(y) if (side=="low") sum(y< -5) else sum(y>5)
  key <- info[c("screen","test_sex","outcome","population","model")]
  record <- data.frame(key,side,tail_n=sum(included),tied=sum(at),take,limit,
        original=mean(x$response[included]),min_mean=mean(lower),max_mean=mean(upper),
        original_events=count(x$response[included]),min_events=min(count(lower),count(upper)),
        max_events=max(count(lower),count(upper)))
  windows <- data.frame(key[rep(1,sum(at)), ],side,site=x$site[at],chrom=x$chrom[at],
                  start=x$start[at],response=x$response[at],chosen=included[at],row.names=NULL)
  list(record=record,windows=windows)
}

# 2. The original quicksort membership remains in 85e. Only the
# descriptive tails use ordering. Neither Q² nor the fitted model
# depends on how a cutoff tie was resolved.
parts <- list()
for (i in seq_len(nrow(ambiguous))) for (side in c("low","high")) {
  if (!ambiguous[[paste0(side,"_tie")]][i]) next
  parts[[length(parts)+1L]] <- inspect_boundary(ambiguous[i, ],side)
}
summary <- bind_rows(lapply(parts,"[[","record"))
windows <- bind_rows(lapply(parts,"[[","windows"))
if (nrow(summary)) {
  stopifnot(all(summary$min_mean<=summary$original & summary$original<=summary$max_mean),
            all(summary$min_events<=summary$original_events & summary$original_events<=summary$max_events))
  print(select(summary,screen,test_sex,population,side,tied,take,min_mean,max_mean,min_events,max_events))
  cat("Largest possible span in percentage points",max(summary$max_mean-summary$min_mean),"\n")
}
write_precise(summary,file.path(window_tables,"tied_bounds.tsv"))
write_precise(windows,file.path(window_tables,"tied_windows.tsv"))
cat(nrow(summary),"tied boundaries saved in",window_tables,"\n")
