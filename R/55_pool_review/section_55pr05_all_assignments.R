# 55_pool_review/section_55pr05_all_assignments.R
# How often does a relabeling yield at least this much separation?
# Unit: one assignment of whole-pool DNA labels, or one of four recorded adult pairs.
# Inputs: 55pr02 four-state and 55pr04 calibrated contrasts.
# Outputs: tables/{calibrated,binned}_{assignments,extremes}.tsv, physical_pairs.tsv and reversal_counts.tsv.
# Working directory: research/R
# Rscript 55_pool_review/section_55pr05_all_assignments.R

suppressPackageStartupMessages(library(dplyr))
source("55_pool_review/pool_assignments.R")
ties <- 1e-9
read_labels <- function(name) data.table::fread(file.path(pool_tables,paste0(name,"_swaps.tsv.gz")),
          colClasses=c(early_bits="character",adult_bits="character"),data.table=FALSE)
calibrated <- read_labels("calibrated")
binned <- read_labels("binned")
codes <- c("early_bits","adult_bits")

# 1. At recorded labels one adult pool pair recurs under both P12
# screens. Collapse to four comparisons before treating them as four
# draws. The t interval is a sensitivity under a common-pair assumption.
physical <- calibrated %>% filter(early_bits=="0000",adult_bits=="0000") %>%
   mutate(pair=paste0(test_sex,3L-adult)) %>%
   group_by(pair,arm) %>% summarise(effect=mean(adult_effect),.groups="drop") %>%
   tidyr::pivot_wider(names_from=arm,values_from=effect) %>% mutate(change=KR-Ac)
print(physical)
half <- qt(.975,3)*sd(physical$change)/sqrt(nrow(physical))
print(c(mean=mean(physical$change),lower=mean(physical$change)-half,upper=mean(physical$change)+half))
write_precise(physical,file.path(pool_tables,"physical_pairs.tsv"))
write_precise(data.frame(n=nrow(physical),mean=mean(physical$change),lo=mean(physical$change)-half,
        hi=mean(physical$change)+half),file.path(pool_tables,"physical_interval.tsv"))

# 2. Estimate each arm as the average over the eight screen and sex
# assignments. Preserve the two separate adult effects alongside their
# signed KR minus Ac contrast. The fully reversed screen can select a
# different population, so it need not negate the original estimate.
for (method in c("calibrated","binned")) {
  data <- if (method=="calibrated") calibrated else binned
  means <- data %>% group_by(early_bits,adult_bits,arm) %>%
    summarise(across(all_of(metrics),mean),n=n(),.groups="drop")
  stopifnot(all(means$n==8))
  kr <- filter(means,arm=="KR")
  ac <- filter(means,arm=="Ac")
  stopifnot(identical(kr[codes],ac[codes]))
  result <- data.frame(kr[codes],kr[metrics]-ac[metrics],Ac=ac$adult_effect,KR=kr$adult_effect)
  write_precise(result,file.path(pool_tables,paste0(method,"_assignments.tsv")))
  if (method=="calibrated") {
    counts <- result %>% mutate(reversed=nchar(gsub("0","",adult_bits))) %>%
       group_by(reversed) %>% summarise(n=n(),minimum=min(adult_effect),maximum=max(adult_effect),.groups="drop")
    print(counts)
    write_precise(counts,file.path(pool_tables,"reversal_counts.tsv"))
    stopifnot(abs(result$adult_effect[result$adult_bits=="0000"]-mean(physical$change))<1e-10)
  }

  # 3. Count the observed assignment in each reference set, retaining
  # ties on both sides. These are finite sharp-null comparisons. They
  # do not represent randomized genotypes in the original experiment.
  scopes <- if (method=="calibrated") "adult" else c("both","adult","P12")
  records <- list()
  for (scope in scopes) {
    x <- switch(scope,adult=filter(result,early_bits=="0000"),P12=filter(result,adult_bits=="0000"),both=result)
    original <- x$early_bits=="0000" & x$adult_bits=="0000"
    stopifnot(sum(original)==1,nrow(x)==if (scope=="both") 256L else 16L)
    for (term in c("adult_effect","P12_effect","interaction","M","H","KR","Ac")) {
      values <- x[[term]]
      observed <- values[original]
      records[[length(records)+1L]] <- data.frame(swapped=scope,term,value=observed,reference_n=length(values),
         smaller_equal=sum(values<=observed+ties),larger_equal=sum(values>=observed-ties),
         absolute_at_least=sum(abs(values)>=abs(observed)-ties),minimum=min(values),maximum=max(values))
    }
  }
  extremes <- bind_rows(records)
  print(filter(extremes,term %in% c("adult_effect","interaction")))
  write_precise(extremes,file.path(pool_tables,paste0(method,"_extremes.tsv")))
  cat(method,nrow(result),"assignments saved in",pool_tables,"\n")
}
