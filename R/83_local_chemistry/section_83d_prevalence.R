# 83_local_chemistry/section_83d_prevalence.R
# How often does a central deficit coexist with higher modification farther away?
# Unit: one original matched window or RING1B summit in a DNA assignment.
# Inputs: 81d unnormalized assignment weights, interval masks and three DNA bands.
# Outputs: 83_local_chemistry/tables/{window_occurrence.tsv.gz,window_averages.tsv,
# assignment_support.rds}
# Working directory: research/R
# Rscript 83_local_chemistry/section_83d_prevalence.R

suppressPackageStartupMessages(library(dplyr))
source("83_local_chemistry/window_changes.R")
tables <- "83_local_chemistry/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
weights <- assigned_weights()
r <- read_panel_map()
masks <- panel_masks()
bands <- c("core","mid","outer")
dna <- setNames(lapply(bands,panel_dna),bands)
r$bin25 <- r$center%/%25000L
r$touching <- overlaps_bed(r,r[r$panel=="element", ])
i <- match(weights$row,r$row)
stopifnot(identical(r$row,masks$row),!anyNA(i))
selected <- weights[masks$windows[i], ]
selected <- selected[order(selected$row,method="radix"), ]
saveRDS(list(weights=selected,regions=r),file.path(tables,"assignment_support.rds"))

# 1. Reproduce the unweighted tally and the corresponding weighted
# percentage for one held comparison. An adverse change is not a
# statistical call at a site. This section uses point differences.
one <- filter(selected,assignment=="w11F",comparison=="raw_U",group=="KR")
rows <- match(one$row,r$row)
observed <- as.data.frame(lapply(dna,function(z) spatial_change(z[rows, ],9L,"T")))
print(head(data.frame(one,observed)))
print(pattern_counts(observed,one$weight,rep(TRUE,nrow(one)))[c("n","retained","lower_core_higher_outer",
             "reverse","lower_core_higher_outer_pct","reverse_pct")])

# 2. Reuse each window's own surroundings. For the single-window
# analysis keep the first stable row in a 25 kb bin. Measure the
# high-depth, visible and whole-chromosome exclusions separately.
summarize_set <- function(x) {
  assignment <- x$assignment[1]
  control <- 8L+(substr(assignment,3,3)=="1")+2L*(substr(assignment,4,4)=="M")
  id <- x[1,c("comparison","group","assignment")]
  i <- match(x$row,r$row)
  sites <- r[i, ]
  core <- dna$core[i, ]
  alternatives <- list(clean_visible=core$readCG==core$nCG & core$readable>=400,
         high_depth=core$nCG5>=3,distal=sites$distal,no_chr8=sites$chr_n!=8,
         few_peaks=sites$active25<=1,single_per_25kb=!duplicated(sites[c("chrom","bin25")]),
         no_element=!sites$touching)
  reports <- list()
  for (field in change_fields) {
    y <- as.data.frame(lapply(dna,function(z) spatial_change(z[i, ],control,field)))
    measured <- is.finite(y$core+y$mid+y$outer)
    tests <- list(main=measured)
    if (field %in% c("T","CAC")) tests <- c(tests,alternatives)
    for (choice in names(tests)) {
      mask <- tests[[choice]]
      if (!any(mask)) next
      stopifnot(all(measured[mask]))
      reports[[paste(field,choice)]] <- data.frame(id,metric=field,subset=choice,
             pattern_counts(y,x$weight,mask),row.names=NULL)
    }
  }
  bind_rows(reports)
}
key <- paste(selected$comparison,selected$group,selected$assignment)
results <- bind_rows(lapply(split(selected,key),summarize_set))
averages <- results %>% group_by(comparison,group,metric,subset) %>%
      summarise(across(where(is.numeric),mean),.groups="drop")
print(averages %>% filter(comparison=="raw_U",group=="KR",metric %in% c("T","T5","pooled")) %>%
       select(metric,subset,n,retained,core,mid,outer))
write_precise(results,file.path(tables,"window_occurrence.tsv.gz"))
write_precise(averages,file.path(tables,"window_averages.tsv"))
cat(nrow(results),"pattern summaries in",tables,"\n")
