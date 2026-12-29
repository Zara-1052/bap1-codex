# Rscript verification/external/check_87t0710.R
source("verification/external/timing_compare.R")
tests <- list()
tag <- c("filter","analysis","estimator")
trials <- file.path(first,"estimates")
samples <- ac_table("ac_samples")
designs <- load_history("designs")
for (d in names(designs)) {
  s <- samples[samples$stage==d,]
  x <- cbind(mutant=as.integer(s$gt=="mut"),model.matrix(~factor(collection)-1,s))
  stopifnot(all(x==designs[[d]]),all(rownames(designs[[d]])==s$sample),qr(x)$rank==ncol(x))
}
tests$lib <- compare_timing("library_values",resampled,trials,c(tag,"sample"),atol=2e-12)
tests$fit <- compare_timing("effects",resampled,trials,c(tag,"adjust","term"))
tests$tracks <- compare_timing("track_effects",audited,file.path(first,"tracks"),
                                c("source","analysis","estimator","adjust","term"))
t <- load_history("track_means")
s <- ac_table("track_values")
track <- do.call(cbind,lapply(seq_len(nrow(samples)),function(i)
  read_npy(file.path(audited,paste0("window_",i-1,".npy")))))
tests$heights <- compare_tables(data.frame(site=as.vector(t$zero)),data.frame(site=as.vector(track)),"all raw heights")
for (k in unique(paste(s$analysis,s$estimator,sep="_"))) {
  x <- s[paste(s$analysis,s$estimator,sep="_")==k,]
  stopifnot(all(x$sample==samples$sample))
  tests[[k]] <- compare_tables(x["value"],data.frame(value=read_npy(file.path(audited,paste0(k,".npy")))),
                               k,numeric_fields="value",atol=2e-12)
}

# Alternative memberships were not archived. The unrounded replay
# exports each group's assignments before fitting the contrasts.
g <- load_history("alternative_groups")
for (i in seq_len(nrow(g$choices))) {
  a <- g$choices[i,]
  for (target in c("Frank","Zhao")) {
    key <- paste(a$zhao_pseudocount,a$frank_score,a$n_strata_given,target,sep="_")
    v <- read_npy(file.path(audited,paste0(key,".npy")))
    tests[[key]] <- compare_tables(g$alternative[[i]][target],setNames(data.frame(v),target),key)
  }
}
rank_fit <- ac_table("group_sensitivity_raw")
tests$groups <- compare_timing("group_sensitivity_raw",audited,file.path(first,"groups"),
            c(names(g$choices),"term"),rank_fit[!startsWith(names(rank_fit),"low_retained")],
            exact=c("n_frank_high","n_zhao_high"))
loo <- ac_table("leave_one_out")
tests$loo <- compare_timing("leave_one_out",resampled,trials,c(tag,"dropped","kind","adjust","term"),
                             loo[setdiff(names(loo),"se")])
tests$vlo <- compare_timing("loo",audited,last,c("series","dropped"),ac_table("verifier_loo"),5L)
bg <- file.path(raw,"background")
w <- load_history("frank_windows")
archive <- read_npz(file.path(bg,"frank_windows.npz"))
for (zone in c("core","near","far")) {
  stopifnot(identical(dim(w[[zone]]),dim(archive[[zone]])))
  tests[[zone]] <- compare_tables(data.frame(n=c(w[[zone]])),data.frame(n=c(archive[[zone]])),
                                  paste("all Frank",zone))
}
tests$bg <- compare_timing("background_library_values",bg,file.path(first,"background"),"sample",atol=2e-12)
tests$enrichment <- compare_timing("background_effects",bg,file.path(first,"background"),
                                   c("statistic","adjust","term"))
save_comparison(do.call(rbind,tests),"verification/external/87t0710.tsv")
