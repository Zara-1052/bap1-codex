# 29_marker_signals/section_29ms06_fixed_markers.R
# Do H3K27me1 or other activity marks distinguish the same H3K36me2-selected summits and flanks?
# Unit    one measured library and fixed summit or paired-side comparison
# Inputs  29ms05 summit panels, 29c12 side counts, 29h02, 29j03 and 29s02–12 fixed weights
# Outputs 29_marker_signals/tables/ side fixed effects, per-library values and additional ub results
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms06_fixed_markers.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/marker_measurements.R")
out <- marker_root
d <- marker_profiles()
flanks <- side_key()
centers <- fixed_center_groups(d)
regions <- fixed_sides(extra=TRUE)
selected <- c("complete","within_gene","nonoverlap","extended","b1","b2","full","raw")
regions <- Filter(function(w)w$scope[1L] %in% selected,regions)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29ms06.1  Compare each library's high and low means ----
# Normal P94 minus P12 and Bap1 mutant minus control use separate
# designs. Collection means show how strongly each preparation
# contributes. Only the genotype panels have several dates.
readout <- function(mark,group,mode,area,summary,details,values,draws,high,low,meta,model) {
  label <- data.table(assay=mark,group=group,mode=mode,area=area,summary=summary)
  result <- assay_estimate(values,draws,model)
  if (mark!="normal") {
    dates <- sort(unique(meta$collection))
    for (i in seq_along(dates)) {
      use <- meta$collection==dates[i]
      value <- values[use]
      n <- length(value)%/%2L
      stopifnot(identical(meta$condition[use],rep(c("ctrl","mut"),each=n)))
      result[,(paste0("collection_",i)):=mean(value[n+seq_len(n)])-mean(value[seq_len(n)])]
    }
  }
  sample <- cbind(label,meta[,.(key,age,condition,rep)],high=high,low=low,contrast=values)
  list(sample=sample,estimate=cbind(label,details,result))
}

# 29ms06.2  Use seven previously defined comparisons between summits ----
# A mean log difference uses an offset of 0.25 CPM. The two
# raw arm means remain available beside either summary.
compare_marker <- function(mark) {
  y <- marker_inputs(mark)
  side <- marker_sides(mark,flanks)
  meta <- side$meta
  stopifnot(identical(y$meta$key,meta$key))
  model <- assay_model(meta)
  center_draw <- resample_sides(d$chrom)
  records <- list()
  for (mode in marker_modes) {
    signal <- y$measurements[[mode]]
    stopifnot(all(meta[[mode]]==signal$total),identical(rownames(signal$rate),d$landmark))
    for (group in names(centers)) {
      w <- centers[[group]]
      high <- colSums(w[,1L]*signal$rate)
      low <- colSums(w[,2L]*signal$rate)
      details <- data.table(n_eligible=nrow(d),n_upper=sum(w[,1L]>0),n_lower=sum(w[,2L]>0),
                            ess=1/sum(rowMeans(w)^2))
      for (summary in c("ratio","meanlog")) {
        a <- between_contrast(signal$rate,w,center_draw,summary,pseudo=.25)
        records[[length(records)+1L]] <- readout(mark,group,mode,"center",summary,
             details,a$point,a$sampled,high,low,meta,model)
      }
    }

    # 29ms06.3  Repeat the paired-side comparison on both orientations ----
    # For paired sides the third statistic is the probability that
    # the nominated flank is higher minus one half. Ties give zero.
    for (x in regions) {
      band <- x$region[1L]
      w <- side_mass(x,flanks)
      use <- rowSums(w)>0
      chr <- flanks$chrom[use]
      draws <- chromosome_draws(chr,seed=720191L)
      boot <- function(z) {
        if (is.null(dim(z))) z <- matrix(z,ncol=1L)
        chromosome_totals(z[use,,drop=FALSE],chr,draws)
      }
      v <- flank_cpm(side,mode,band)
      a <- oriented_signals(v,w,.25,boot)
      details <- data.table(n_eligible=nrow(x),n_upper=sum(use),n_lower=sum(use),ess=1/sum(rowSums(w)^2))
      for (summary in names(a$observed))
        records[[length(records)+1L]] <- readout(mark,x$scope[1L],mode,band,summary,details,
              a$observed[[summary]],a$sampled[[summary]],a$high,a$low,meta,model)
    }
  }
  effects <- rbindlist(lapply(records,"[[","estimate"))
  samples <- rbindlist(lapply(records,"[[","sample"))
  print(effects[mode=="map30" & summary=="ratio" & group %in% c("timing_base","complete"),
       .(assay,group,area,estimate,low,high,chr_low,chr_high)])
  prefix <- file.path(marker_folder(mark),paste0("side_",mark,"_fixed"))
  write_precise(effects,paste0(prefix,".tsv.gz"))
  write_precise(samples,paste0(prefix,"_libraries.tsv.gz"))
  model
}
models <- parallel::mclapply(marker_cases,compare_marker,mc.cores=workers)
bad <- which(!vapply(models,is.list,TRUE))
if (length(bad)) stop(marker_cases[bad[1L]]," ",models[[bad[1L]]])
saveRDS(setNames(models,marker_cases),file.path(out,"fixed_marker_models.rds"))
cat("Saved",length(models),"fixed chromatin comparisons in",out,"\n")
