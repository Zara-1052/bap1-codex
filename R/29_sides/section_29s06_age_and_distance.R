# 29_sides/section_29s06_age_and_distance.R
# Is the change with age stronger in the nominated band than in its neighbors?
# Unit    one orientation model, H3K27me3 measurement and age contrast across the same weighted loci
# Inputs  29s02 and 29s04 masses, 29s05 template panels and 29i03 plotted tracks
# Outputs 29_sides/tables/ side_plot and side_raw inference, library values and chromosome resamples
# From research/R in mariner_env run
# Rscript 29_sides/section_29s06_age_and_distance.R

library(data.table)
setDTthreads(1L)
source("29_sides/oriented_me3.R")
out <- side_root
d <- side_key()
sets <- side_assignments()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s06.1  Resample the observed chromosomes, keeping both flanks together ----
# The five held chromosomes allow enumeration of all 5^5 samples.
# For the full set, use 3,000 multinomial draws with the original
# generator. A draw is shared by all libraries and distance bands.
chromosomes <- lapply(sets,function(w) {
  p <- rowSums(side_mass(w,d))
  sort(unique(d$chrom[p>0]),method="radix")
})
patterns <- vapply(chromosomes,paste,"",collapse=",")
templates <- chromosomes[!duplicated(patterns)]
draws <- lapply(templates,chromosome_draws,seed=720191L)
names(draws) <- unique(patterns)
saveRDS(draws,file.path(out,"side_draws.rds"))
print(vapply(draws,nrow,1L))
i <- which(vapply(sets,function(w) w$driver[1L]=="k36me2" && w$region[1L]=="outer" &&
      w$scope[1L]=="complete" && w$model[1L]=="local" && w$frac[1L]==.25,TRUE))
stopifnot(length(i)==1L)
main <- side_mass(sets[[i]],d)
cat(sum(rowSums(main)>0),"outer sites with nonzero mass, effective count",1/sum(rowSums(main)^2),"\n")

# 29s06.2  Contrast nominated and opposite flanks, then compare bands ----
# Measure the pooled log ratio, mean log difference and tendency
# to exceed the opposite flank, giving ties half credit. Difference
# the same library across regions before any genotype or age test.
measure_assignment <- function(j,panel,mode) {
  w <- sets[[j]]
  key <- cbind(w[1L,..side_groups],mode=mode)
  mass <- side_mass(w,d)
  p <- rowSums(mass)
  used <- p>0
  draw <- draws[[patterns[j]]]
  bootstrap <- function(y) {
    if (is.null(dim(y))) y <- matrix(y,ncol=1L)
    chromosome_totals(y[used,,drop=FALSE],d$chrom[used],draw)
  }
  values <- resampled <- libraries <- list()
  for (band in bands) {
    answer <- oriented_signals(panel$values[[band]],mass,panel$pseudo,bootstrap)
    values[[band]] <- answer$observed
    resampled[[band]] <- answer$sampled
    libraries[[band]] <- cbind(key,data.table(where=band,sample=panel$ids,
         stage=rep(age_labels,each=8L),condition=rep(rep(c("ctrl","mut"),each=4L),2L),rep=rep(1:4,4L),
         upper=answer$high,lower=answer$low,ratio=answer$observed$ratio,
         meanlog=answer$observed$meanlog,probability=.5+answer$observed$probability))
  }
  region <- key$region
  for (other in setdiff(bands,region)) {
    label <- paste(region,"minus",other,sep="_")
    values[[label]] <- Map(`-`,values[[region]],values[[other]])
    resampled[[label]] <- Map(`-`,resampled[[region]],resampled[[other]])
  }

  # 29s06.3  Keep library uncertainty and chromosome sensitivity separate ----
  # Paired animal differences give the primary interval. Reweighting
  # chromosomes holds the animal panel fixed and tests spatial support.
  adult <- adult_index(key$scope)
  results <- list()
  for (where in names(values)) for (measure in names(values[[where]])) {
    x <- values[[where]][[measure]]
    effect <- age_effect(x[1:8],x[adult])
    spatial <- side_age_limits(resampled[[where]][[measure]],adult)
    results[[length(results)+1L]] <- cbind(key,where=where,measure=measure,effect,spatial,
                                           ess=1/sum(p^2),n_loci=sum(used))
  }
  list(samples=rbindlist(libraries),inference=rbindlist(results))
}

# 29s06.4  Repeat the fixed comparisons on each independent count definition ----
for (source in c("plot","raw")) {
  parameters <- if (source=="plot") "plot" else setdiff(side_modes,"plot")
  reports <- samples <- list()
  for (mode in parameters) {
    panel <- me3_panel(mode,d)
    results <- parallel::mclapply(seq_along(sets),measure_assignment,panel=panel,mode=mode,mc.cores=workers)
    bad <- which(!vapply(results,is.list,TRUE))
    if (length(bad)) stop(mode," comparison ",bad[1L]," ",results[[bad[1L]]])
    reports[[mode]] <- rbindlist(lapply(results,"[[","inference"))
    samples[[mode]] <- rbindlist(lapply(results,"[[","samples"))
    print(reports[[mode]][driver=="k36me2" & measure=="ratio" & model=="local" & frac==.25 &
       where==region & scope=="complete",.(mode,region,early,adult,interaction,low,high,
                             interaction_chr_low,interaction_chr_high)])
  }
  prefix <- file.path(out,paste0("side_",source))
  write_precise(rbindlist(reports),paste0(prefix,"_inference.tsv.gz"))
  write_precise(rbindlist(samples),paste0(prefix,"_samples.tsv.gz"))
  cat("Saved",prefix,"age contrasts and per-library data\n")
}
