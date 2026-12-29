# 56_direction/discordant_draws.R
# For each matched dyad, ask which side is modified when exactly one
# of two independently drawn calls is modified. Keep discordant mass
# distinct from the number of sites.
source("56_direction/nuclear_pairs.R")
discordant_series <- c("granule","WGBS","TAB","Li39","nano")
discordant_fields <- c("n","favored","other","mean","one","plus","high_only","low_only")
discordant_stats <- c("by_exposure","MH","shared_motifs","shared_pairs","info","effective_weight")
discordant_outcomes <- c("oriented","high_pct","other_pct","mean","one_fraction","favorable_discordance",
                         "orientation_log_odds","favored_coordinate_is_plus")

# Return a pair of comparable samples per rule. For granule nuclei
# the two source halves play the role of the two external animals.
# Every record retains its original index on the common site grid.
discordant_inputs <- function(series,panel) {
  samples <- list()
  if (series=="granule") {
    roster <- read.delim(file.path(direction_tables,"atlas_sources.tsv"))
    same <- readRDS(file.path(direction_tables,"paired_nuclei.rds"))$Granule
    stopifnot(identical(roster$acc,names(same)),length(same)==96L)
    for (half in 0:1) {
      j <- half+1L
      samples$aggregate[[j]] <- pooled_pair(read_half("Granule",half))
      within <- do.call(rbind,unname(same[roster$half==half]))
      samples$one_pair[[j]] <- subset(within,plus_n==1 & minus_n==1)
      samples$same_cell[[j]] <- within
    }
  } else if (series=="nano") {
    counts <- paired_calls("nano")
    i <- which(panel$nano_main)
    for (label in c("T","H")) for (j in 1:2)
      samples[[label]][[j]] <- data.frame(site=i,plus_m=counts[[label]][i,j,1],plus_n=counts$n[i,j,1],
                                       minus_m=counts[[label]][i,j,2],minus_n=counts$n[i,j,2])
  } else {
    study <- study_animals(panel,series)
    # The earlier interface returned a percentage. The current one
    # returns a fraction, so multiplying by depth recovers the count.
    i <- which(study$eligible & minimum_count(study$depth)>0)
    groups <- if (series=="Li39") c("WT","KO") else c("7w","79w")
    for (k in 1:4) {
      j <- 1L+(k-1L)%%2L
      name <- groups[1L+(k-1L)%/%2L]
      p <- study$rate[i,k,]
      n <- study$depth[i,k,]
      m <- round(p*n)
      stopifnot(min(p)>=0,max(p)<=1,max(p)>.5,max(abs(m/n-p))<1e-8)
      d <- data.frame(site=i,plus_m=m[,1],plus_n=n[,1],minus_m=m[,2],minus_n=n[,2])
      samples[[name]][[j]] <- d
      samples[[paste0(name,"_depth3")]][[j]] <- subset(d,plus_n>=3 & minus_n>=3)
    }
  }
  samples
}

# Build the four screen-specific tables using each actual motif as
# one stratum. The 21 bp placebo uses the shifted motif itself.
discordant_cells <- function(d,panel,rule,single=FALSE) {
  i <- which(rule$keep[d$site])
  site <- d$site[i]
  flip <- rule$sign[site]<0
  word <- if (rule$shift) panel$shift[site] else panel$code[site]
  p <- d$plus_m[i]/d$plus_n[i]
  q <- d$minus_m[i]/d$minus_n[i]
  high <- ifelse(flip,q,p)
  low <- ifelse(flip,p,q)
  one <- d$plus_n[i]==1 & d$minus_n[i]==1
  stopifnot(all(is.finite(high)),all(is.finite(low)),min(high,low)>=0,max(high,low)<=1)
  values <- cbind(n=1,favored=high,other=low,mean=(high+low)/2,one,plus=!flip,
         high_only=high*(1-low),low_only=(1-high)*low)
  stopifnot(max(abs(values[,"high_only"]-values[,"low_only"]-high+low))<1e-8)
  if (single) stopifnot(all(one),all(values[,7:8]==round(values[,7:8])))
  code <- (panel$chrom[site]-1L)*4096L+word
  cells <- list()
  for (screen in age_screens) for (group in c("gain","loss")) {
    take <- which(panel_mask(panel,group,screen)[site])
    means <- rowsum(values[take,,drop=FALSE],code[take],reorder=FALSE)
    stopifnot(sum(means[,"n"])==length(take))
    cells[[paste(screen,group)]] <- means
  }
  list(site=site,word=word,flip=flip,values=cells)
}
# Recover a matrix of 4096 motifs by 8 fields. Empty chromosome
# contributions remain zero. The same word always occupies the same row.
word_blocks <- function(cells) {
  code <- as.integer(rownames(cells))
  x <- matrix(0,19L*4096L,length(discordant_fields))
  x[code+1L,] <- cells
  dim(x) <- c(4096L,19L,length(discordant_fields))
  dimnames(x) <- list(NULL,autosomes,discordant_fields)
  list(total=apply(x,c(1,3),sum),by_chr=x)
}
