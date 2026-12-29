# 56_mixtures/section_56mx10_pilot_amounts.R
# Do the two pilot pairs show opposite responses across the chromatin groups?
# Unit: a normal gain window with a measurement in both animals when required.
# Inputs: 56h pilot counts, 56mx05 laboratory DNA, mark assignments and age screens.
# Outputs: 56_mixtures/tables/mature_pilot_splits.tsv.gz, pilot_region_sets.rds
# and pilot_unavailable.tsv with exclusions after deletion.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx10_pilot_amounts.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/pilot_amounts.R")
tiles <- tile_input()
w <- tiles$windows
pilot <- paired_calls("pilot")
modes <- c("all_lab","shared_pilot","shared_2")
stopifnot(identical(dimnames(pilot)[[2]],pilot_ids))

# 1. Merge counts over the two observed sides. Each mouse has
# equal weight in its pair regardless of how deeply it was sampled.
n <- pilot[,,1,"n"]+pilot[,,2,"n"]
m <- pilot[,,1,"m"]+pilot[,,2,"m"]
rate <- 100*m/n
stopifnot(all(is.finite(rate)==(n>0)))
first <- pilot_pairs[[1]]
common <- rowSums(n[,first]>0)==2L
print(head(data.frame(tiles$sites[common,],rate[common,first],window_start=w$start[tiles$sites$window[common]])))

# 2. Keep the two measured genotypes of the adult batch omitted from
# each screening comparison. Retain the two other categories too,
# including the windows excluded from both arms in 56mx07.
sets <- effects <- skipped <- list()
for (screen in age_screens) {
  k <- gain_roles(screen,tiles$roster)
  pair <- 3L-as.integer(substr(screen,2,2))
  ids <- pilot_pairs[[pair]]
  observed <- rate[,ids]
  least <- pmin(n[,ids[1]],n[,ids[2]])
  masks <- list(all_lab=rep(TRUE,nrow(n)),shared_pilot=least>=1L,shared_2=least>=2L)
  groups <- gain_classes(w,screen)
  for (mode in modes) {
    flag <- masks[[mode]]
    estimates <- pilot_windows(tiles,observed,flag,mode!="all_lab")
    changes <- pilot_changes(estimates,k)
    window <- estimates$window
    panels <- list()
    for (group in pilot_arms) {
      i <- which(groups[window,group])
      rows <- window[i]
      panels[[group]] <- data.frame(window=rows,n=estimates$n[i])
      meta <- data.frame(group,mode,screen,pair,windows=length(i),dyads=sum(estimates$n[i]),
                        candidates=sum(groups[,group]))
      result <- pilot_region_effects(changes[i,,drop=FALSE],w$chrom[rows])
      if (is.null(result)) {
        skipped[[length(skipped)+1L]] <- data.frame(meta,reason="empty full or deletion set")
        next
      }
      effects[[length(effects)+1L]] <- data.frame(meta[rep(1,nrow(result)),],result,row.names=NULL)
    }
    sets[[paste(screen,mode)]] <- list(site=which(flag),panels=panels)
    cat(screen,mode,length(window),"windows before chromatin selection\n")
  }
}
observations <- bind_rows(effects)
missing <- bind_rows(skipped)
if (!nrow(missing)) missing <- data.frame(observations[0,c("group","mode","screen","pair","windows","dyads","candidates")],
                                          reason=character())
print(missing)
print(filter(observations,group=="K4_RING",mode=="shared_pilot",term %in% c("WGBS","adult","WGBS_more5")) %>%
        select(screen,pair,windows,dyads,candidates,term,value,hits))
write_precise(observations,file.path(mixture_folder,"mature_pilot_splits.tsv.gz"))
write_precise(missing,file.path(mixture_folder,"pilot_unavailable.tsv"))
saveRDS(sets,file.path(mixture_folder,"pilot_region_sets.rds"))
cat(nrow(observations),"observed terms saved in",mixture_folder,"\n")
