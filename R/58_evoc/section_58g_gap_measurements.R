# 58_evoc/section_58g_gap_measurements.R
# When the strand gap narrows, does the favored strand fall or the other rise?
# Unit: the same dyad in four age and genotype pools within an assignment.
# Inputs: 58c counts, 57a adult EM, 01f donor links, 53d scores and 56a selection.
# Outputs: 58_evoc/tables/rates{,_by_screen,_support}.tsv.gz and rate_omissions.rds
# Working directory: research/R
# Rscript 58_evoc/section_58g_gap_measurements.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/paired_assays.R")
source("58_evoc/side_intervals.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
rules <- c("all1","all3","joint1","joint3","within3")
data <- paired_strands()
jobs <- chemical_assignments()
directions <- side_definitions(data$design)
print(data$samples)

# 1. Define the higher scoring strand from the biochemistry alone.
# Strong means a difference of at least two single-strand DNMT3A SDs.
# First use every pool with both strands covered in evoC.
one <- jobs[["11F"]]
gain <- screen_sites(data$panel,one$screen)$gain
strong <- oriented_sites(gain,directions$strong,data$common,1L,data$chrom,data$panel$start)
print(strong$support)
j <- which(strong$reverse)[1L]
i <- strong$index[j]
print(data$panel[i,1:7])
print(data$design[i, ])
print(data$value[i,one$test, ,"T"])
observed <- side_means(data,one,strong)
print(data.frame(observed$tags,observed$values[1, , ])[observed$tags$chemical=="T", ])

# 2. Compare less restrictive thresholds, alignment of TET and DNMT3A,
# and the shifted-flank control. Only the joint subsets require EM too.
# Keep support even when the smallest omission falls below 100 sites.
measure_screen <- function(job) {
  masks <- screen_sites(data$panel,job$screen)
  held <- Reduce(pmin,as.data.frame(data$each[,job$test]))
  stopifnot(all(held>=data$common))
  support <- fits <- outcomes <- list()
  for (group in evoc_groups) for (rule in rules) {
    if (rule=="within3" && !group %in% c("gain","gain_KR","gain_Aclow")) next
    joint <- startsWith(rule,"joint")
    depth <- if (joint) data$joint else if (rule=="within3") held else data$common
    methods <- if (startsWith(rule,"all")) names(directions) else "strong"
    for (method in methods) {
      if (method %in% c("shift","strong_TET") && !group %in% c("gain","loss","stable")) next
      s <- oriented_sites(masks[[group]],directions[[method]],depth,if (endsWith(rule,"1")) 1L else 3L,
                           data$chrom,data$panel$start)
      label <- paste(group,rule,method)
      key <- data.frame(group,rule,method)
      meta <- data.frame(key,screen=as.integer(job$screen),sex=job$sex)
      sample_names <- as.list(setNames(data$pools$sample_id[job$test],stage_names))
      support[[label]] <- data.frame(meta,s$support,sample_names)
      if (s$support$fewest_after_omit<100) next
      change <- side_means(data,job,s,joint)
      outcomes[[label]] <- data.frame(meta,sites=length(s$index),change$tags,change$values[1, , ])
      fits[[label]] <- side_record(key,change$tags,change$values)
    }
  }
  cat(job$screen,job$sex,length(fits),"of",length(support),"comparisons retained\n")
  list(support=bind_rows(support),fits=fits,observed=bind_rows(outcomes))
}
result <- parallel::mclapply(jobs,measure_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(result[[bad[1]]])
names(result) <- names(jobs)
support <- bind_rows(lapply(result,"[[","support"))
observations <- bind_rows(lapply(result,"[[","observed"))
fits <- lapply(result,"[[","fits")

# 3. Compare the signed gap with the mean of the two strands. The
# adult labels select genotype effects within the same assignments.
rates <- side_intervals(fits,jobs)
print(rates %>% filter(group=="gain",method=="strong",rule=="all1",effect=="adult",
            chemical %in% evoc_forms) %>% select(chemical,side,value,lo,hi,pool_lo,pool_hi))
print(rates %>% filter(group=="gain",method=="strong",rule=="joint1",effect=="adult",
            chemical %in% c("T","EM","evoC_minus_EM"),side=="gap") %>%
            select(chemical,value,lo,hi,pool_lo,pool_hi))
saveRDS(fits,file.path(evoc_tables,"rate_omissions.rds"))
write_precise(support,file.path(evoc_tables,"rates_support.tsv.gz"))
write_precise(observations,file.path(evoc_tables,"rates_by_screen.tsv.gz"))
write_precise(rates,file.path(evoc_tables,"rates.tsv.gz"))
cat(nrow(rates),"strand estimates in",evoc_tables,"\n")
