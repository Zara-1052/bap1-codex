# 24_normalization/bin_matrices.R
# The five count releases use a common column order keyed by library.
source("24_normalization/endpoint_counts.R")
suffixes <- c(main="",s1="_ds1p45M_s1",s2="_ds1p45M_s2",s3="_ds1p45M_s3",k36="_k36")
panel_libraries <- function(all,release) {
  if (release=="main") return(all[mark!="H3K36me2"])
  if (release=="k36") return(all[system=="esc" & mark %in% c("input","H3K36me2")])
  all[system=="adult" & mark=="H2AK119ub"]
}
table_file <- function(root,stem,release) file.path(root,paste0(stem,suffixes[[release]],".tsv"))
matrix_file <- function(root,system,mark,release)
  file.path(root,"matrices",paste0(system,"_",mark,suffixes[[release]],".rds"))
bin_file <- function(root,system) file.path(root,"matrices",paste0(system,"_bins.rds"))

# Build within-chromosome block IDs. The last block never wraps into
# the following chromosome. Keep partial blocks distinct from empty ones.
block_id <- function(bins,k) {
  first <- cumsum(c(0L,head(ceiling(table(factor(bins$chrom,levels=mouse_autosomes))/k),-1L)))
  as.integer(first[match(bins$chrom,mouse_autosomes)]+bins$start%/%(1000L*k)+1L)
}
aggregate_counts <- function(x,index) {
  y <- rowsum(x,index,reorder=FALSE)
  rownames(y) <- NULL
  stopifnot(all(colSums(y)==colSums(x)),all(y>=0L))
  y
}

# For each library recover counts in increasing chromosome order.
# No fitted values are involved in this transformation.
collect_library <- function(record,branch) {
  results <- record$counts[[branch]]
  stopifnot(identical(names(results),mouse_autosomes))
  summary <- Reduce(`+`,lapply(results,"[[","stats"))
  info <- record$library
  draw <- record$draws[[branch]]
  n <- if (branch=="full") record$eligible else length(draw$sample)
  pk <- unlist(lapply(results,"[[","pk"),use.names=FALSE)
  filtered <- unlist(lapply(results,"[[","pk_readable"),use.names=FALSE)
  kb <- unlist(lapply(results,"[[","kb"),use.names=FALSE)
  meta <- info[,.(name,system,mark,run,unit,genotype)]
  meta[,`:=`(n_loaded=record$eligible,n_kept=n,n_readable=summary[["N"]],downsample=draw$probability,
        seed=if(branch=="full") 1L else as.integer(sub("^s","",branch)),unique_esc=FALSE,n_peaks=length(pk))]
  counts <- as.data.table(as.list(summary[names(summary)!="n_far100_check"]))
  entry <- cbind(meta,counts,info[,.(sex,age)])
  stopifnot(sum(kb)==entry$N,all(filtered<=pk),sum(pk)<=n)
  list(summary=entry,kb=kb,peaks=pk,filtered=filtered,
       histograms=lapply(results,"[[","hist"),occupied=lapply(results,"[[","occupied"))
}

# Count zero-height bins in the union by subtracting this library's
# nonzero coverage from the support common to the whole mark.
coverage_histogram <- function(per_library,mask_dir,system) {
  rules <- names(per_library[[1L]]$histograms[[1L]])
  support <- list()
  for (chr in mouse_autosomes) {
    mask <- readRDS(file.path(mask_dir,paste0(system,"_",chr,".rds")))
    n <- length(mask$class)
    union <- logical(n)
    for (record in per_library)
      union <- union | unpack_selection(record$occupied[[chr]],n)
    support[[chr]] <- data.table(chrom=chr,mask=rules,
          included=vapply(mask$masks[rules],function(m)sum(union & !m),integer(1L)))
  }
  totals <- rbindlist(support)
  distributions <- list()
  for (key in names(per_library)) {
    records <- per_library[[key]]$histograms
    for (rule in rules) {
      parts <- lapply(records,"[[",rule)
      h <- integer(max(lengths(parts)))
      for (j in seq_along(parts)) {
        rows <- seq_along(parts[[j]])
        h[rows] <- h[rows]+parts[[j]]
      }
      eligible <- totals[mask==rule,sum(included)]
      absent <- eligible-sum(h)
      stopifnot(absent>=0L)
      distributions[[paste(key,rule)]] <- data.table(name=key,mask=rule,
          height=0:length(h),bins=c(absent,h))
    }
  }
  list(support=totals,hist=rbindlist(distributions))
}

