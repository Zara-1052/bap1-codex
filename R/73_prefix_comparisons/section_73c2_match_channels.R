# 73_prefix_comparisons/section_73c2_match_channels.R
# Is the TKO shift still stronger in late-site cores after balancing coverage?
# Unit: a weighted read event in one of four genotype-by-assay groups.
# Inputs: 73c1 events with density and state labels, 72a chromosome draws.
# Outputs: 73_prefix_comparisons/tables/raw_support.tsv.gz,
# match_strata.tsv.gz and match_eligibility.tsv
# Working directory: research/R
# Rscript 73_prefix_comparisons/section_73c2_match_channels.R

suppressPackageStartupMessages(library(dplyr))
source("73_prefix_comparisons/matched_events.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
events <- readRDS(file.path(prefix_tables,"eligible_events.rds"))
draws <- rbind(observed=rep(1,19),pc_draws())
min_mass <- 25
matching <- c("none","density","wt","p7")
adjustments <- c("none","wt","p7")

# 1. Inspect the strict 64-base TKO and WT1 core comparison first.
# Missing channels get zero mass for all four assays. Every supported
# channel has the same total weight, even if many more reads hit WT1.
late <- filter(events,group=="pc_late",window=="core",strict)
matched <- event_weights(late,"p7")
print(head(filter(matched$table,mass>0)))
print(channel_sums(late,matched$w))
print(table(late$channel,used=matched$w>0))
core <- 100*channel_sums(late,matched$w*(late$y-late$wt))/channel_sums(late,matched$w)
print(core)
print(prefix_effect(rbind(core)))

# 2. Count actual supported observations and calculate effective n
# separately. Hold weights fixed when resampling whole chromosomes.
# Recalculate denominators on every draw, always in the same order.
compare_events <- function(x,method) {
  weights <- event_weights(x,method)
  w <- weights$w
  mass <- channel_sums(x,w)
  den <- draws %*% event_sums(x,w)
  eligible <- min(mass)>=min_mass && min(den)>0
  flags <- data.frame(min_mass=min(mass),empty=sum(rowSums(den==0)>0),eligible)
  if (!eligible) return(list(strata=weights$table,checks=flags))
  stopifnot(max(abs(mass/mass[1]-1))<1e-9)
  count <- setNames(tabulate(x$ch[w>0],nbins=4),prefix_labels)
  neff <- mass^2/channel_sums(x,w*w)
  adjusted <- list()
  for (key in adjustments) {
    residual <- if (key=="none") x$y else x$y-x[[key]]
    numerator <- draws %*% event_sums(x,w*residual)
    rates <- 100*numerator/den
    adjusted[[key]] <- prefix_effect(rates)
  }
  list(strata=weights$table,checks=flags,profiles=adjusted,n=c(count,min_effective_n=min(neff)))
}

# 3. The spatial contrast uses the same chromosome draws for both
# windows. Flanks and cores each have their own supported bins.
estimates <- strata <- checks <- list()
for (name in sort(unique(events$group))) {
  panel <- events[events$group==name, ]
  for (strict_only in 0:1) {
    filtered <- panel[panel$strict>=strict_only, ]
    for (method in matching) {
      samples <- lapply(split(filtered,filtered$window),compare_events,method=method)
      key <- function(win) paste(name,strict_only,method,win)
      condition <- function(win) list(group=name,strict=strict_only,match=method,window=win)
      for (win in names(samples)) {
        strata[[key(win)]] <- data.frame(condition(win),samples[[win]]$strata)
        checks[[key(win)]] <- data.frame(condition(win),samples[[win]]$checks)
      }
      used <- Filter(function(x) x$checks$eligible,samples)
      if (all(c("core","flank") %in% names(used))) {
        shift <- Map(`-`,used$core$profiles,used$flank$profiles)
        used$coreMinusFlank <- list(profiles=shift,n=setNames(rep(NA_real_,5),names(used$core$n)))
      }
      for (win in names(used)) {
        sample <- used[[win]]
        for (adjust in adjustments) {
          intervals <- prefix_limits(sample$profiles[[adjust]],"mark") %>% rename(estimate=mean)
          estimates[[paste(key(win),adjust)]] <- data.frame(condition(win),adjust,intervals,as.list(sample$n))
        }
      }
    }
  }
  cat(name,nrow(panel),"eligible assignments\n")
}
contrasts <- bind_rows(estimates)
print(filter(contrasts,strict==1,match=="p7",adjust=="wt",mark=="h",
             group %in% c("pc_late","pc_early")))
print(filter(contrasts,strict==1,group=="pc_late",mark=="h",window=="coreMinusFlank"))
write_precise(contrasts,file.path(prefix_tables,"raw_support.tsv.gz"))
write_precise(bind_rows(strata),file.path(prefix_tables,"match_strata.tsv.gz"))
write_precise(bind_rows(checks),file.path(prefix_tables,"match_eligibility.tsv"))
cat(nrow(contrasts),"matched and unmatched comparisons saved in",prefix_tables,"\n")
