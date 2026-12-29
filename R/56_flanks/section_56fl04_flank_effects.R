# 56_flanks/section_56fl04_flank_effects.R
# Which part of sequence preference changes between ages or genotypes?
# Unit: an animal contrast or the mean of the two nanopore mice.
# Inputs: 56fl03 estimates for every mouse with all 19 deletions.
# Outputs: 56_flanks/tables/flank_basis.tsv.gz, flank_basis_jackknife.rds
# and flank_contrasts.rds for the separate screens.
# Working directory: research/R
# Rscript 56_flanks/section_56fl04_flank_effects.R

suppressPackageStartupMessages(library(dplyr))
source("56_flanks/flank_comparisons.R")
data <- readRDS(file.path(flank_tables,"animal_fits.rds"))
tags <- data$tags

# 1. For a seven-week vs 79-week difference, first average the two
# animals within each age group. For the pilot match by adult batch.
# In each assay keep the terms in points and log2 odds distinct.
i <- with(tags,which(dataset=="WGBS" & depth=="standard" & group=="gain" & split=="11"))
first <- setNames(data$estimates[i],tags$sample[i])
ages <- flank_contrasts(first,"WGBS","11")
print(ages$difference["full",,])
stopifnot(max(abs(ages$difference-ages$perturbed+ages$control))<1e-8)
by_screen <- split(seq_len(nrow(tags)),do.call(paste,tags[c("dataset","depth","group","split")]))
changes <- list()
for (i in by_screen) {
  assay <- tags$dataset[i[1]]
  screen <- tags$split[i[1]]
  fits <- setNames(data$estimates[i],tags$sample[i])
  contrasted <- flank_contrasts(fits,assay,screen)
  for (effect in names(contrasted)) {
    key <- paste(assay,tags$depth[i[1]],tags$group[i[1]],effect)
    changes[[key]][[screen]] <- contrasted[[effect]]
  }
}
complete <- vapply(changes,function(x) setequal(names(x),age_screens),TRUE)
changes <- changes[complete]
for (group in c("gain","loss")) {
  x <- changes[[paste("pilot standard",group,"difference")]]
  if (length(x)) {
    changes[[paste("pilot standard",group,"pair1")]] <- x[c("12","22")]
    changes[[paste("pilot standard",group,"pair2")]] <- x[c("11","21")]
  }
}

# 2. Contrast the selected trajectory groups within a matched
# omission and screen. Subtract estimates, preserving their scale.
for (name in grep(" gain ",names(changes),value=TRUE)) {
  gain <- changes[[name]]
  loss <- changes[[sub(" gain "," loss ",name)]]
  if (is.null(loss)) next
  stopifnot(setequal(names(gain),names(loss)))
  changes[[sub(" gain "," gain_minus_loss ",name)]] <- Map("-",gain,loss[names(gain)])
}
saveRDS(changes,file.path(flank_tables,"flank_contrasts.rds"))

# 3. Retain a zero-based row index connecting each line of the
# effect table to its full estimate and chromosome omissions.
rows <- estimates <- list()
for (name in sort(names(changes),method="radix")) {
  result <- flank_interval(changes[[name]])
  key <- strsplit(name," ",fixed=TRUE)[[1]]
  rows[[name]] <- data.frame(dataset=key[1],depth=key[2],group=key[3],effect=key[4],result$summary)
  estimates[[name]] <- result$deletions
}
all <- bind_rows(rows)
all$index <- seq_len(nrow(all))-1L
matrix <- do.call(rbind,unname(estimates))
dimnames(matrix) <- list(NULL,c("full",autosomes))
stopifnot(!anyDuplicated(all[flank_keys]),all(all$value==matrix[,"full"]))
print(all %>% filter(depth=="standard",group=="gain",effect %in% c("difference","average"),
              method=="points",term %in% c("A","additive","residual","A_after_bases")) %>%
              select(dataset,effect,term,value,lo,hi))
write_precise(all,file.path(flank_tables,"flank_basis.tsv.gz"))
saveRDS(matrix,file.path(flank_tables,"flank_basis_jackknife.rds"))
cat(nrow(all),"effects and genomic intervals in",flank_tables,"\n")
