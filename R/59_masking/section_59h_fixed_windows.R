# 59_masking/section_59h_fixed_windows.R
# How sensitive is chromatin change to the reference at fixed DNA-response windows?
# Unit: one of 131,550 nonoverlapping DNA tiles in one normal-pool assignment.
# Inputs: 45a and 45ae windows, 46c bin counts, 55b2 balance weights, 59e mapping counts.
# Outputs: 59_masking/tables/paired_{study}_{counts,samples,effects}.tsv.gz,
# paired_{study}_genome.rds and {fixed_groups,omissions}.rds
# Working directory: research/R
# Rscript 59_masking/section_59h_fixed_windows.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/paired_signals.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
panel <- response_panel()
tiles <- readRDS("45_acquisition/tables/windows.rds")
frozen <- data.table::fread("55_regulatory/ordered/upward_ub_weights.tsv.gz",
                             data.table=FALSE,na.strings="NA")
offset <- .25
stopifnot(identical(panel$chrom,tiles$chrom),all(panel$start==tiles$start),
          !is.unsorted(match(panel$chrom,autosomes)))

# 1. Use exactly the original labels and balance weights in both
# mappings, before asking whether new raw selection behaves similarly.
# A split assigns different normal controls to screening and testing.
sets <- fixed_groups(panel,frozen)
saveRDS(sets,file.path(mask_tables,"fixed_groups.rds"))
print(sapply(sets,function(x) vapply(x,function(w) sum(w>0),integer(1))))

# 2. Examine one comparison on the lab index. The H3K27ac-loss
# label itself includes information from this assay. Its estimated
# change tests sensitivity to remapping on a selected set.
example <- paired_frames(selected_pairs("ac_2","lab"))
ac <- window_changes(example,"near","unique",offset)
show <- which(sets[["11"]]$Ac>0)
print(head(data.frame(tiles[show,c("chrom","start")],ac$count[show, ],ac$summary[show, ])))
print(window_omissions(ac,show,sets[["11"]]$Ac[show],panel$chrom,offset)[1:3, ])

# 3. The centered 1 kb window in these four lab alignments should
# also be recoverable from the independent grids in 46c. Sum four
# 250 bp bins for every position, without using the 59e counts.
for (k in seq_len(nrow(example$roster))) {
  run <- example$roster$run[k]
  rebuilt <- integer(nrow(panel))
  for (chr in autosomes) {
    rows <- which(panel$chrom==chr)
    i <- panel$start[rows]%/%250L
    counts <- readRDS(file.path("46_ring_dna/grids",run,paste0(chr,".rds")))[,"unique"]
    rebuilt[rows] <- counts[i]+counts[i+1L]+counts[i+2L]+counts[i+3L]
  }
  if (any(rebuilt!=ac$count[,k])) stop(run," ",which(rebuilt!=ac$count[,k])[1])
  cat(run,length(rebuilt),"recounts agree\n")
}

# 4. For each policy retain the per-library measurements, observed
# unweighted frequencies and weighted averages. The mean of log
# changes, difference of mean logs and log ratio of aggregate signal
# need not agree when local coverage varies.
paired_effects <- function(study) {
  details <- samples <- scores <- list()
  genome <- panel[c("chrom","start")]
  before <- selected_pairs(study,"lab")
  for (index in paired_indices(study)) {
    roster <- selected_pairs(study,index)
    for (field in c("label","condition","raw","after","assay","run"))
        stopifnot(identical(before[[field]],roster[[field]]))
    measurements <- paired_frames(roster)
    for (rule in mask_rules) for (band in mask_bands) {
      if (rule!="unique" && band!="near") next
      value <- window_changes(measurements,band,rule,offset)
      if (rule=="unique" && band=="near") {
        for (name in names(value$summary)) genome[[paste(index,name,sep="_")]] <- value$summary[[name]]
      }
      for (split in names(sets)) for (group in names(sets[[split]])) {
        if (rule!="unique" && !group %in% c("KR","Ac","KR_balance","Ac_balance")) next
        weight <- sets[[split]][[group]]
        i <- which(weight>0)
        w <- weight[i]
        profile <- window_omissions(value,i,w,panel$chrom,offset)
        key <- paste(index,rule,band,group)
        scores[[key]][[split]] <- profile
        id <- paste(key,split)
        label <- list(index=index,rule=rule,band=band,group=group,split=as.integer(split))
        good <- value$covered[i]
        delta <- value$summary$logFC[i]
        details[[id]] <- data.frame(label,n=length(i),n3=sum(good),n_gain=sum(good & delta>.5),
                     n_loss=sum(good & delta< -.5),as.list(profile[1, ]))
        samples[[id]] <- data.frame(label,run=roster$run,condition=roster$condition,
            cpm=drop(crossprod(w,value$cpm[i, ,drop=FALSE])),
            fragments=colSums(value$count[i, ,drop=FALSE]),denominator=value$denominator,row.names=NULL)
      }
    }
  }
  # 5. Average the four screens, preserving each omitted chromosome
  # before differencing the references. Use 18 degrees of freedom.
  summary <- contrasts_by_index(scores)
  effects <- lapply(names(summary),function(key) {
    label <- strsplit(key," ",fixed=TRUE)[[1]]
    interval <- genomic_interval(summary[[key]]) %>% rename(term=measure)
    data.frame(index=label[1],filter=label[2],band=label[3],group=label[4],interval)
  })
  list(details=bind_rows(details),samples=bind_rows(samples),effects=bind_rows(effects),
       genome=genome,omissions=summary)
}

omissions <- list()
for (study in names(pairs_by_study)) {
  result <- paired_effects(study)
  file <- file.path(mask_tables,paste0("paired_",study))
  print(filter(result$effects,filter=="unique",band=="near",term %in% c("log_ratio","mean_log","aggregate"),
                   group %in% c("KR_minus_Ac","KR_balance_minus_Ac_balance")))
  write_precise(result$details,paste0(file,"_counts.tsv.gz"))
  write_precise(result$samples,paste0(file,"_samples.tsv.gz"))
  write_precise(result$effects,paste0(file,"_effects.tsv.gz"))
  saveRDS(result$genome,paste0(file,"_genome.rds"))
  omissions[[study]] <- result$omissions
  cat(study,nrow(result$effects),"effects and intervals\n")
}
saveRDS(omissions,file.path(mask_tables,"omissions.rds"))
cat("Saved the fixed-window comparisons in",mask_tables,"\n")
