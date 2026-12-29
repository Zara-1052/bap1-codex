# 29_sides/section_29s19_non_cg_on_each_side.R
# Does the flank with the higher H3K36me2 response also show a larger non-CG change?
# Unit    one paired region and sequence class, minimum observed sites, selection scheme and assay
# Inputs  29s16–17 observed cytosines and context sums, 29s02, 29s04 and 29s12 orientations
# Outputs 29_sides/tables/noncg/ paired-side comparisons, per-mouse values and unsupported tests
# From research/R in mariner_env run
# Rscript 29_sides/section_29s19_non_cg_on_each_side.R

library(data.table)
setDTthreads(1L)
source("29_sides/non_cg_contrasts.R")
out <- ch_root
sites <- side_key()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
initial <- c("complete","within_gene","nonoverlap","held","normal","raw")
later <- c("no_pair1","z","b1","b2","rna","full_no_rna","full","full_K27","full_B2",
           "k36_only","baseline","with_ub","with_ac","without_k36")
assignments <- fixed_sides(TRUE)

# 29s19.1  Require support on the less-covered side in every library ----
# Never substitute another cytosine for a missing one. All-mouse
# intersections and individual coverage test different populations.
# Insufficient site or chromosome support is an explicit result.
test_sides <- function(y,where,weights,key,minimum) {
  left <- where$left
  right <- where$right
  valid <- rowSums(y$n[left,]<minimum | y$n[right,]<minimum)==0L
  selected <- paired_sides(weights,sites,valid)
  i <- selected$use
  chr <- sites$chrom[i]
  tags <- cbind(key,min_n=minimum)
  stats <- cbind(tags,selected$stats)
  if (sum(i)<50L || uniqueN(chr)<5L) return(list(effect=cbind(stats,reported=FALSE)))
  counts <- rbind(y$n[left[i],],y$n[right[i],])
  w <- selected$w
  boot <- resample_sides(chr)
  arms <- oriented_pair(w,y$rate[left[i],],y$rate[right[i],])
  contrast <- arms$upper-arms$lower
  stopifnot(all(is.finite(contrast)))
  upper <- colSums(arms$upper)
  lower <- colSums(arms$lower)
  observed <- colSums(contrast)
  sampled <- boot(contrast)/as.vector(boot(rowSums(w)))
  estimate <- library_effect(observed,sampled)
  effect <- cbind(stats,reported=TRUE,estimate,min_coverage=min(counts),
         med_coverage=median(counts),nchrom=uniqueN(chr),
         upper_change=condition_shift(upper),lower_change=condition_shift(lower))
  libraries <- cbind(tags,data.table(library=colnames(counts),n_window_sides=nrow(counts),
     n_cytosines=colSums(counts),median_cytosines=apply(counts,2L,median),
     upper=upper,lower=lower,contrast=observed))
  list(effect=effect,library=libraries)
}

# 29s19.2  Check 1, 10 and 50 cytosines on the complete selection ----
# The remaining models address the outer 11–50 kb interval and
# three candidate contexts at a ten-cytosine minimum. Separate
# the original controls from later assay-specific adjustments.
for (experiment in c("pilot","combined")) {
  windows <- read_ch_windows(experiment)
  methods <- if (experiment=="combined") "combined" else setdiff(names(ch_mice),"combined")
  designs <- expand.grid(context=names(ch_categories),method=methods,stringsAsFactors=FALSE)
  position <- list()
  for (band in bands) for (side in directions)
    position[[band]][[side]] <- ch_index(windows,sites,band,side)
  compare_context <- function(i) {
    method <- designs$method[i]
    context <- designs$context[i]
    y <- ch_rates(windows,method,context)
    results <- list()
    for (weights in assignments) {
      scope <- weights$scope[1L]
      band <- weights$region[1L]
      if (!scope %in% c(initial,later)) next
      if (scope!="complete" && (band!="outer" || !context %in% c("CA","CAC","CY"))) next
      key <- data.table(source=method,context=context,region=band,scope=scope)
      thresholds <- if (scope=="complete") c(1L,10L,50L) else 10L
      for (minimum in thresholds)
        results[[length(results)+1L]] <- test_sides(y,position[[band]],weights,key,minimum)
    }
    list(effects=rbindlist(lapply(results,"[[","effect"),fill=TRUE),
         libraries=rbindlist(lapply(results,"[[","library"),fill=TRUE))
  }
  records <- parallel::mclapply(seq_len(nrow(designs)),compare_context,mc.cores=workers)
  bad <- which(!vapply(records,is.list,TRUE))
  if (length(bad)) stop(designs$method[bad[1L]]," ",records[[bad[1L]]])
  effects <- rbindlist(lapply(records,"[[","effects"),fill=TRUE)
  libraries <- rbindlist(lapply(records,"[[","libraries"))
  print(effects[scope=="complete" & region=="outer" & min_n==10L,
               .(source,context,n,estimate,low,high,chr_low,chr_high)])
  print(effects[,.N,by=reported])
  for (extra in c(FALSE,TRUE)) {
    use <- if (extra) later else initial
    name <- paste0("side_noncg_",experiment,if (extra) "_extra" else "")
    write_precise(effects[scope %in% use],file.path(out,paste0(name,"_effects.tsv")))
    write_precise(libraries[scope %in% use],file.path(out,paste0(name,"_libraries.tsv.gz")))
    cat("Saved",nrow(effects[scope %in% use]),"comparisons in",name,"\n")
  }
}
