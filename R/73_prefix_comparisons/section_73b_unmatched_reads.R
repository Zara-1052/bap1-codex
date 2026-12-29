# 73_prefix_comparisons/section_73b_unmatched_reads.R
# Does a shift in raw C frequency support the signal in fitted tracks?
# Unit: an event at a CpG, with up to four different coverages.
# Inputs: 69i annotated R1 calls, 72a chromosome draws and 73a assignments.
# Outputs: 73_prefix_comparisons/tables/raw_by_chrom.tsv.gz,
# raw_contrasts.tsv.gz and missing_support.tsv
# Working directory: research/R
# Rscript 73_prefix_comparisons/section_73b_unmatched_reads.R

suppressPackageStartupMessages(library(dplyr))
source("73_prefix_comparisons/prefix_rates.R")
source("shared/precision.R")
draws <- rbind(observed=rep(1,19),pc_draws())
min_total <- 50L
half <- 7L
data.table::setDTthreads(1L)

# 1. Keep the first call at a given start, except in the all-hit
# sensitivity. Adjusting for P7 or WT on the opposite strand asks
# whether different baselines at sampled positions drive the result.
# The last method compares the two fitted tracks at these same events.
summarize_events <- function(x,assay) {
  mark <- if (endsWith(assay,"Ox")) "m" else "s"
  p7 <- x[[paste0("p7opp",mark)]]
  wt <- x[[paste0("wtopp",mark)]]
  tk <- x[[paste0("tkopp",mark)]]
  y <- x$y
  first <- x$first==1L
  early <- x$block<half
  count <- function(rule,signal,allow=first) {
    use <- allow & is.finite(signal)
    data.frame(method=rule,n=sum(use),raw=sum(y[use]),total=sum(signal[use]))
  }
  # The archived track-minus-track subtraction used two float32
  # inputs. The other subtractions used a double-precision call.
  bind_rows(count("raw",y),count("all",y,TRUE),count("p7",y-p7),count("wt",y-wt),
            count("wt_first_half",y-wt,first & early),count("wt_last_half",y-wt,first & !early),
            count("matched",y-wt,first & is.finite(tk)),count("opp_mle",float32(tk-wt)))
}
summarize_assay <- function(assay) {
  data <- prefix_data(assay)
  hits <- prefix_membership(assay)
  rows <- lapply(seq_along(hits$events),function(i) {
    x <- data[hits$events[[i]], ,drop=FALSE]
    info <- hits$lookup[i,c("assay","chrom","group","window")]
    data.frame(as.list(info),summarize_events(x,assay),row.names=NULL)
  })
  bind_rows(rows)
}
tkOx <- summarize_assay("tkOx")
print(filter(tkOx,chrom=="chr1",group=="pc_late",window=="core"))
chromosome_sums <- bind_rows(tkOx,lapply(prefix_labels[-1],summarize_assay))
write_precise(chromosome_sums,file.path(prefix_tables,"raw_by_chrom.tsv.gz"))

# 2. Estimate a proportion in each channel before subtracting
# control from TKO. A chromosome absent from a panel supplies zero
# observations. Flag a window if any draw loses an entire channel.
comparison <- function(rows) {
  counts <- prefix_matrices(rows,"n")
  totals <- prefix_matrices(rows,"total")
  n <- draws %*% counts
  eligible <- all(n[1, ]>=min_total) && all(n>0)
  support <- data.frame(smallest_channel=min(n[1, ]),empty_draws=sum(rowSums(n==0)>0),eligible)
  if (!eligible) return(list(support=support))
  rates <- 100*(draws %*% totals)/n
  list(support=support,values=cbind(prefix_effect(rates),rates),n=colSums(counts))
}
late <- filter(chromosome_sums,group=="pc_late",method=="wt",window=="core")
print(prefix_matrices(late,"n"))
print(prefix_limits(comparison(late)$values))

# 3. Subtract flanks within each draw. The core and flank have
# separate denominators. No single count describes their difference.
contrasts <- support <- list()
sets <- split(chromosome_sums,list(chromosome_sums$group,chromosome_sums$method),drop=TRUE)
for (rows in sets) {
  d <- lapply(split(rows,rows$window),comparison)
  group <- rows$group[1]
  method <- rows$method[1]
  for (win in names(d)) {
    support[[paste(group,method,win)]] <- data.frame(group,method,window=win,d[[win]]$support)
  }
  d <- Filter(function(x) x$support$eligible,d)
  if (all(c("core","flank") %in% names(d))) {
    d$coreMinusFlank <- list(values=d$core$values-d$flank$values,n=setNames(rep(NA_real_,4),prefix_labels))
  }
  for (win in names(d)) {
    result <- d[[win]]
    contrasts[[paste(group,method,win)]] <- data.frame(group,method,window=win,
                  prefix_limits(result$values),as.list(result$n))
  }
}
missing_support <- bind_rows(support) %>% filter(!eligible)
estimates <- bind_rows(contrasts)
print(missing_support)
print(filter(estimates,group=="pc_late",term=="h",window=="coreMinusFlank"))
write_precise(missing_support,file.path(prefix_tables,"missing_support.tsv"))
write_precise(estimates,file.path(prefix_tables,"raw_contrasts.tsv.gz"))
cat(nrow(estimates),"unmatched contrasts in",prefix_tables,"\n")
