# 43_specificity/section_43c_collection_split.R
# Does an ATAC change in one collection predict the same direction in the other?
# Unit: site for ranking, collection for replication, DNA pool for intervals.
# Inputs: 20d distinct-fragment counts, 41f/l and 42d/f sites and paired DNA.
# Outputs: 43_specificity/tables/split_*.tsv and deciles.rds for all selections.
# Working directory: research/R
# Rscript 43_specificity/section_43c_collection_split.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/age_effects.R")
source("shared/precision.R")
source("shared/quantile_bins.R")
source("43_specificity/atac_collections.R")
tables <- "43_specificity/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
paths <- c(frank = "41_development/tables/frank",lineage = "42_lineage/tables")
pools <- dna_pools()
atac <- atac_libraries()
dates <- sort(unique(atac$collection))
marks <- filter(primary_tracks(),mark %in% c("ub","ac","me3","atac"),stage %in% c("adult","P12"))
widths <- c(core = 401L,near = 1001L)
thresholds <- c(2,10)
data.table::setDTthreads(2)
np <- reticulate::import("numpy",convert=FALSE)

# 1. Rank mature and unassigned sites alike. Every site must be measured
# in the DNA center and flanks. No lab ATAC significance test selects them.
load_reference <- function(panel) {
  path <- paths[[panel]]
  sites <- readRDS(file.path(path,"anchors.rds"))
  dna <- readRDS(file.path(path,"paired_dna.rds"))
  allowed <- if (panel == "frank") sites$clean & sites$distal else sites$primary
  use <- which(allowed & dna$paired)
  counts <- fragment_signal(panel,sites,atac)
  signals <- readRDS(file.path(path,"near.rds"))
  stopifnot(all(signals$index_anchor == seq_len(nrow(sites)) - 1L))
  matrices <- list()
  zones <- c(core="core",flank="flank",spatial="core_minus_flank")
  for (name in names(zones)) {
    region <- dna[[zones[[name]]]]
    matrices[[paste0(name,"_m")]] <- region$mc[use, ]
    matrices[[paste0(name,"_h")]] <- region$hmc[use, ]
    matrices[[paste0(name,"_sum")]] <- (region$mc[use, ] + region$hmc[use, ])
  }
  list(sites=sites[use, ], index = use, dna=matrices, signal=as.matrix(signals[use,marks$track]),
       atac=lapply(counts,function(x) x[use, ,drop=FALSE]))
}
lineage <- load_reference("lineage")
march <- collection_change(lineage$atac$core,atac,dates[1])
july <- collection_change(lineage$atac$core,atac,dates[2])
selected <- which(march$mean_signal >= 10)
ranked <- data.frame(lineage$sites[selected,c("chrom","center")], train_atac=march$change[selected],
                     holdout_atac=july$change[selected], decile=quantile_bins(march$change[selected],10,FALSE))
print(head(ranked))
print(aggregate(cbind(train_atac,holdout_atac) ~ decile,ranked,mean))

# 2. For chromatin, first find the mean signal across a decile, then
# subtract mean log2 signals across libraries. The secondary marks were
# stored and reduced as float32. Compare against double precision too.
other_marks <- function(x) {
  # NumPy's pairwise single-precision sum along each contiguous column.
  add <- function(v) as.numeric(reticulate::py_to_r(np$sum(np$array(v,dtype="float32"))))
  library_mean <- float32(apply(x,2,add) / nrow(x))
  logged <- array_from_file(np$log2(np$array(library_mean,dtype="float32")))
  direct <- log2(colMeans(x))
  groups <- split(seq_len(nrow(marks)), list(marks$stage,marks$mark),drop = TRUE)
  bind_rows(lapply(groups,function(i) {
    mut <- i[marks$condition[i]=="mut"]
    ctrl <- i[marks$condition[i]=="ctrl"]
    a <- float32(add(logged[mut])/length(mut))
    b <- float32(add(logged[ctrl])/length(ctrl))
    data.frame(stage=marks$stage[i[1]], mark=marks$mark[i[1]],delta=float32(a-b),
               double_delta=mean(direct[mut])-mean(direct[ctrl]))
  }))
}

# 3. The training threshold is the mean across both genotypes. Held-out
# ATAC has no influence on ranks, thresholds or the CpGs to be measured.
split_collection <- function(input,panel,window,train,threshold) {
  test <- setdiff(dates,train)
  counts <- input$atac[[window]]
  held <- atac$collection == test
  fit <- collection_change(counts,atac,train)
  replication <- collection_change(counts,atac,test)
  keep <- which(fit$mean_signal >= threshold)
  bins <- quantile_bins(fit$change[keep],10,drop_duplicates=FALSE)
  stopifnot(setequal(bins,1:10))
  width <- widths[[window]]
  info <- data.frame(reference=panel,width,train,test,min_signal=threshold)
  support <- data.frame(info,n_eligible=nrow(counts),n=length(keep),training_mean=mean(fit$mean_signal[keep]),
                        rho=cor(fit$change[keep],replication$change[keep],method="spearman"))
  assignments <- data.frame(chrom=input$sites$chrom[keep],center=input$sites$center[keep],train,
     train_atac=fit$change[keep],holdout_atac=replication$change[keep],reference=panel,decile=bins)
  effects <- libraries <- marks <- levels <- list()
  for (k in 1:10) {
    i <- keep[bins == k]
    # Every region has one vote per pool. The aggregate ATAC log2 uses
    # no pseudocount because every decile has nonzero signal.
    outcome <- vapply(input$dna,function(x) colMeans(x[i, ,drop=FALSE]),numeric(nrow(pools)))
    average <- colMeans(counts[i, ,drop=FALSE])
    score <- log2(average)
    stopifnot(all(is.finite(score)))
    levels[[k]] <- list(dna=outcome,atac=score,n=length(i))
    row <- data.frame(info,decile=k,n=length(i))
    libraries[[k]] <- data.frame(row,sample=atac$sample,gt=atac$gt,holdout=held,value=unname(score),
                                  mean_fragments_per_10M=unname(average))
    row <- data.frame(row,training=mean(fit$change[i]),holdout=mean(replication$change[i]),
             frac_lower=mean(replication$change[i]<0),frac_higher=mean(replication$change[i]>0))
    effects[[k]] <- data.frame(row,outcome=names(input$dna),
          mean_ctrl=colMeans(outcome[9:12, ]), mean_mut=colMeans(outcome[13:16, ]),
          adult_interval(outcome,pools), early=colMeans(outcome[5:8, ] - outcome[1:4, ]), row.names=NULL)
    if (threshold==10 && width==401)
      marks[[k]] <- data.frame(row,other_marks(input$signal[i, ,drop=FALSE]))
  }

  # 4. Compare lowest with highest decile within each library. The test
  # ATAC samples are disjoint. Both ranks reuse the same DNA libraries.
  lower <- levels[[1]]
  upper <- levels[[10]]
  ratio <- lower$atac - upper$atac
  mut <- ratio[held & atac$gt=="mut"]
  ctrl <- ratio[held & atac$gt=="ctrl"]
  interval <- adult_interval(lower$dna - upper$dna,pools)
  contrast <- data.frame(info,n_low=lower$n,n_high=upper$n,outcome=names(input$dna),
                         difference=interval$delta,lo=interval$lo,hi=interval$hi,
                         test_atac=mean(mut)-mean(ctrl),largest_pair=max(mut)-min(ctrl))
  list(support=support,effects=bind_rows(effects),libraries=bind_rows(libraries),marks=bind_rows(marks),
       contrasts=contrast,assignments=assignments)
}

# 5. Interchange collections, then change panel, window size and threshold.
results <- list()
for (panel in names(paths)) {
  current <- if (panel=="lineage") lineage else load_reference(panel)
  for (window in names(widths)) for (train in dates) for (threshold in thresholds) {
    key <- paste(panel,window,train,threshold)
    results[[key]] <- split_collection(current,panel,window,train,threshold)
    cat(key,results[[key]]$support$n,"eligible\n")
  }
}
saveRDS(lapply(results,"[[","assignments"),file.path(tables,"deciles.rds"))
for (tag in c("support","effects","libraries","contrasts","marks")) {
  output <- bind_rows(lapply(results,"[[",tag))
  if (tag=="marks") {
    write_precise(output,file.path(tables,"signal_precision.tsv"))
    output <- select(output,-double_delta)
  }
  if (tag=="contrasts") print(filter(output,outcome=="spatial_h"))
  write_precise(output,file.path(tables,paste0("split_",tag,".tsv")))
}
cat("Collection-split analyses saved in",tables,"\n")
