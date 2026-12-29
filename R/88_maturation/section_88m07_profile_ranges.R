# 88_maturation/section_88m07_profile_ranges.R
# How far can replacing normal profiles move each spatial contrast?
# Unit: the range of a signed contrast within one held-out pool assignment.
# Inputs: 88m05 eleven-digit chromosome totals and 88m06 shared draws and omissions.
# Outputs: tables/{cg,cac}_{profiles,bounds}.tsv, {cg,cac}_assignments.tsv.gz.
# Working directory: research/R
# Rscript 88_maturation/section_88m07_profile_ranges.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/draw_profiles.R")
draws <- load_mature("chromosome_draws")
eligible <- read_mature("omitted_bounds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Use the seven mature classes, P7, P21 and two laboratory
# controls. Each sample can be any mixture of the allowed profiles
# provided it uses the same proportions at all genomic locations.
cg <- read_sums("cg")
example <- filter(cg,support=="c7_depth5",panel=="raw_U")
reference <- reference_sets("cg","c7_depth5")$combined
values <- profile_draws(example,panels$raw_U,unique(c(lab_names,reference)),draws)
spatial <- values$difference$core_outer
bound <- exchange_range(spatial,reference)
print(bound$assignments)
print(lapply(bound$estimates,bootstrap_summary))

# 2. Repeat on each eligible population, preserving the order of
# reference profiles so the first maximum wins any exact tie.
one_population <- function(i,sets,total) {
  key <- sets[i,c("code","support","panel")]
  origin <- total[total$support==key$support & total$panel==key$panel,]
  groups <- reference_sets(key$code,key$support)
  labels <- if (key$code=="cg") lab_names else c("adult_C","adult_M")
  columns <- unique(c(labels,unlist(groups,use.names=FALSE)))
  arms <- panels[[key$panel]]
  series <- profile_draws(origin,arms,columns,draws)
  levels <- assignment <- results <- list()
  for (arm in names(series)) for (band in tests) {
    measured <- series[[arm]][[band]]
    observed <- measured[,,"adult_M"]-measured[,,"adult_C"]
    for (profile in c(columns,"effect")) {
      y <- if (profile=="effect") observed else measured[,,profile]
      levels[[length(levels)+1L]] <- data.frame(key,arm,band,profile,bootstrap_summary(rowMeans(y)))
    }

    # 3. A positive excess rules out any replacement of these
    # measured means on this support. A nonpositive excess alone
    # cannot identify a mixture that fits the other outcomes.
    for (ref in names(groups)) {
      if (length(groups[[ref]])<2L) next
      range <- exchange_range(measured,groups[[ref]])
      tag <- data.frame(key,ref,arm,band)
      assignment[[length(assignment)+1L]] <- data.frame(tag[rep(1,8),],range$assignments,row.names=NULL)
      for (metric in names(range$estimates))
        results[[length(results)+1L]] <- data.frame(tag,metric,bootstrap_summary(range$estimates[[metric]]))
    }
  }
  cat(key$code,key$support,key$panel,length(results),"bounds\n")
  list(profiles=bind_rows(levels),assignments=bind_rows(assignment),bounds=bind_rows(results))
}
for (code in c("cg","cac")) {
  population <- eligible[eligible$code==code & !eligible$omit,]
  total <- if (code=="cg") cg else read_sums(code)
  estimates <- parallel::mclapply(seq_len(nrow(population)),one_population,sets=population,total=total,
                               mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(estimates,is.list,TRUE))
  if (length(bad)) stop(estimates[[bad[1]]])
  profiles <- bind_rows(lapply(estimates,"[[","profiles"))
  assignments <- bind_rows(lapply(estimates,"[[","assignments"))
  bounds <- bind_rows(lapply(estimates,"[[","bounds"))
  print(filter(bounds,panel=="raw_U",arm=="difference",band=="core_outer",metric=="excess"))
  write_precise(profiles,file.path(mature_tables,paste0(code,"_profiles.tsv")))
  write_precise(assignments,file.path(mature_tables,paste0(code,"_assignments.tsv.gz")))
  write_precise(bounds,file.path(mature_tables,paste0(code,"_bounds.tsv")))
}
cat("Saved population means and replacement bounds in",mature_tables,"\n")
