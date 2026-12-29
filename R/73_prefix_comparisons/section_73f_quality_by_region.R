# 73_prefix_comparisons/section_73f_quality_by_region.R
# Does the central Q20 filter favor one allele in the TKO libraries?
# Unit: a 64-base R1 hit in a seven-million-read prefix, prior to mate checks.
# Inputs: 69d unfiltered hits, retained WT2 .qual records, 71c anchors and 73a windows.
# Outputs: 73_prefix_comparisons/tables/quality_{impact,cycles}.tsv and *_first.rds
# Working directory: research/R
# Rscript 73_prefix_comparisons/section_73f_quality_by_region.R

suppressPackageStartupMessages(library(dplyr))
source("73_prefix_comparisons/read_windows.R")
source("69_strand_index/prefix_records.R")
source("69_strand_index/whole_library.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
threshold <- 20L
channels <- c(prefix_labels,"wt2Ox","wt2Bs")
focus <- c("pc_late","pc_early","pc_both","long_both","long_neither","frank_late","gc_late_pc_late")
elements <- pc_elements()
windows <- bind_rows(prefix_windows(),anchor_windows(elements,element_groups(elements),"frank_late")) %>%
           filter(group %in% focus)
stopifnot(setequal(unique(windows$group),focus))

# 1. For each strand and read offset the first high-quality hit can
# follow an earlier low-quality one. Make both decisions in read order.
# The early prefix profile instead chose the first 40-base Q20 hit.
first_calls <- function(x) {
  selected <- x$phred>=threshold
  key <- data.table::as.data.table(x[c("chr","pos","strand","offset")])
  first <- !duplicated(key)
  first_q <- selected
  first_q[selected] <- !duplicated(key[selected])
  data.frame(selected,first,first_q)
}
example <- quality_events(pc_runs[1])
flags <- first_calls(example)
print(table(first=flags$first,first_after_Q=flags$first_q))
id <- which(!flags$first & flags$first_q)[1]
trace <- example$chr==example$chr[id] & example$pos==example$pos[id] &
         example$strand==example$strand[id] & example$offset==example$offset[id]
print(head(data.frame(example,flags)[trace, ]))

# 2. Compute C retention and T retention with separate denominators.
# For first starts, the base itself can change if the retained read
# changes. The shift is in percentage points within a single run.
quality_effect <- function(y,flags) {
  rates <- function(all,q20,policy) {
    n <- sum(all)
    c <- sum(y[all])
    high <- sum(q20)
    c_high <- sum(y[q20])
    if (!high) return(NULL)
    data.frame(dedup=policy,n_all=n,C_all=c,n_Q20=high,C_Q20=c_high,
      p_C_all=c/n,p_C_Q20=c_high/high,retain_C=if (c>0) c_high/c else NA_real_,
      retain_T=if (n>c) (high-c_high)/(n-c) else NA_real_,shift_pp=100*(c_high/high-c/n))
  }
  bind_rows(rates(rep(TRUE,length(y)),flags$selected,"none"),
            rates(flags$first,flags$first_q,"first"))
}
print(quality_effect(example$y,flags))

# 3. Apply the same core priority within each set as in 73a.
# Events with no target region still enter the autosomal comparison
# and the table of retention by zero-based read cycle and allele.
regional_quality <- function(run,label,x) {
  flags <- first_calls(x)
  saveRDS(flags,file.path(prefix_tables,paste0(run,"_first.rds")))
  cycles <- data.frame(x[c("offset","y")],selected=flags$selected) %>%
       group_by(offset,y) %>% summarise(sum=sum(selected),size=n(),mean=mean(selected),
                                .groups="drop") %>% mutate(run=run)
  hits <- list()
  by_chr <- split(seq_len(nrow(x)),x$chr)
  for (i in seq_along(chromosomes)) {
    rows <- by_chr[[as.character(i)]]
    local <- windows[windows$chrom==chromosomes[i], ]
    membership <- event_membership(x$pos[rows],local)
    for (key in names(membership)) {
      hits[[key]] <- c(hits[[key]],rows[membership[[key]]$index])
    }
  }
  hits[["autosomes all"]] <- seq_len(nrow(x))
  stats <- lapply(names(hits),function(key) {
    labels <- strsplit(key," ",fixed=TRUE)[[1]]
    rows <- hits[[key]]
    stopifnot(!anyDuplicated(rows))
    delta <- quality_effect(x$y[rows],flags[rows, ])
    if (!nrow(delta)) return(NULL)
    data.frame(run,label,group=labels[1],window=labels[2],delta)
  })
  list(impact=bind_rows(stats),cycles=cycles)
}
by_run <- list()
for (i in seq_along(pc_runs)) {
  data <- quality_events(pc_runs[i])
  cat(pc_runs[i],channels[i],nrow(data),"strict R1 events\n")
  by_run[[i]] <- regional_quality(pc_runs[i],channels[i],data)
}
impact <- bind_rows(lapply(by_run,"[[","impact"))
cycles <- bind_rows(lapply(by_run,"[[","cycles"))
print(filter(impact,group=="autosomes",dedup=="none"))
print(filter(impact,group=="pc_late",dedup=="first"))
write_precise(impact,file.path(prefix_tables,"quality_impact.tsv"))
write_precise(cycles,file.path(prefix_tables,"quality_cycles.tsv"))
cat(nrow(impact),"regional and autosomal comparisons saved in",prefix_tables,"\n")
