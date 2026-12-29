# 59_cerebellar_dnmt/section_59dn18_raw_positions.R
# How many eligible dyads lose observations under each modified-CH filter?
# Unit: a covered strand on the complete eligible grid before genotype comparisons.
# Inputs: 59dn17 full CG files if recovered, 56ga02 release, 56d He, 53g windows.
# Outputs: 59_cerebellar_dnmt/raw/grid_counts.tsv, logged_overlap.tsv,
# logged_removals.tsv and, only with full call files, independent/<run>_terms.rds.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn18_raw_positions.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/filter_regions.R")
status <- read.delim(file.path(dnmt_raw,"raw_availability.tsv"))
observed <- read.delim(file.path(dnmt_raw,"logged_calls.tsv"))
pairs <- read.delim(file.path(dnmt_raw,"logged_counts.tsv"))
scores <- dnmt_scores()
released <- setNames(lapply(gabel_ids[1:4],gabel_calls),dnmt_names[1:4])
he <- lapply(c("GSM4154655","GSM4154659"),function(id) readRDS(file.path("56_direction",paste0(id,".rds"))))
folder <- file.path(dnmt_raw,"independent")
dir.create(folder,showWarnings=FALSE)
stopifnot(identical(status$run,paste0("SRR",1930024:1930027)))

# 1. Account for missing call files explicitly. Only a complete run
# can enter the raw effect calculation. Validate the logged examples
# against their own first-pair QC, even if there were no retained calls.
full <- vector("list",4)
for (j in 1:4) {
  run <- status$run[j]
  check_raw_calls(observed[observed$run==run,],pairs[pairs$run==run,])
  if (status$source[j]=="summary_only") next
  calls <- read.delim(status$calls[j])
  qc <- if (status$source[j]=="full_mates") read.delim(file.path(folder,paste0(run,"_qc.tsv"))) else
        read.delim(file.path(study_archive,"results/raw_qc.tsv"))
  check_raw_calls(calls,qc[qc$run==run,])
  full[[j]] <- calls
}

# 2. Read exact position membership independently of raw coverage.
# Join both the first-pair examples and any available full call files
# to this universe. The example results never enter a genotype effect.
logged_overlap <- dropped <- counts <- list()
whole <- vector("list",4L)
for (chr in autosomes) {
  grid <- raw_grid(chr)
  counts[[chr]] <- grid$counts
  for (j in 1:4) {
    sample <- dnmt_names[j]
    run <- status$run[j]
    main <- released[[sample]][[chr]][grid$index,,,drop=FALSE]
    examples <- observed[observed$run==run & observed$chrom==chr,]
    measured <- filter_array(examples,grid$pos)
    for (label in names(cutoffs)) {
      arm <- filtered_positions(measured$counts,cutoffs[label])
      logged_overlap[[length(logged_overlap)+1L]] <- data.frame(chrom=chr,
            release_overlap(sample,label,arm,main,measured$row))
      if (length(measured$row)) dropped[[length(dropped)+1L]] <- data.frame(chrom=chr,
           filter_support(grid$tags[measured$row,,drop=FALSE],sample,label,arm))
    }
    if (is.null(full[[j]])) next
    calls <- full[[j]][full[[j]]$chrom==chr,]
    sequence <- reference_bytes(chr)
    stopifnot(all(sequence[calls$pos+1L]==charToRaw("C")),all(sequence[calls$pos+2L]==charToRaw("G")))
    mapped <- filter_array(calls,grid$pos)
    i <- mapped$row
    exact <- grid$index[i]
    d <- list(pos=grid$pos[i],code=grid$code[i],near=grid$near[i],tags=grid$tags[i,,drop=FALSE])
    rates <- lapply(he,function(z) 100*z[[chr]][exact,,"m"]/z[[chr]][exact,,"n"])
    reference <- (rates[[1]]+rates[[2]])/2
    for (label in names(cutoffs)) {
      q <- filtered_positions(mapped$counts,cutoffs[label])
      whole[[j]][[chr]][[label]] <- list(overlap=release_overlap(sample,label,q,main,i),
              removed=filter_support(d$tags,sample,label,q),summaries=raw_sums(d,q,scores,reference))
    }
  }
  cat(chr,length(grid$pos),"exact sequence matches\n")
}
available <- bind_rows(counts) %>% group_by(group,screen) %>% summarise(across(c(windows,grid,exact),sum),.groups="drop")
eligible <- read.delim(file.path(dnmt_tables,"eligible.tsv"))
stopifnot(all(available==eligible))
write_precise(available,file.path(dnmt_raw,"grid_counts.tsv"))
write_precise(bind_rows(logged_overlap),file.path(dnmt_raw,"logged_overlap.tsv"))
removed <- bind_rows(dropped)
if (!nrow(removed)) removed <- data.frame(chrom=character(),sample=character(),filter=character(),touched=integer())
write_precise(removed,file.path(dnmt_raw,"logged_removals.tsv"))
for (j in 1:4) if (length(whole[[j]])) {
  saveRDS(whole[[j]],file.path(folder,paste0(status$run[j],"_terms.rds")))
}
cat("Full per-CG series available for",sum(lengths(whole)>0),"runs. Results under",dnmt_raw,"\n")
