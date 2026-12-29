# From research/R in mariner_env after replay_61p.py   Rscript verification/rna/check_61p_designs.R
source("verification/rna/state_tables.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
designs <- read.delim("verification/rna/61p_history.tsv")
digest <- function(x) {
  bytes <- writeBin(as.numeric(x),raw(),size=8L,endian="little")
  digest::digest(bytes,algo="sha256",serialize=FALSE)
}
elements <- read61("elements.rds")
normal <- setNames(lapply(series,function(k) read61(paste0("profiles_",k,".rds"))),series)
technical <- sequence_covariates(elements)
end <- bulk_counts()
records <- list()
experiments <- strsplit(Sys.getenv("ATAC_MATCH","reference,control,sensitivity"),",")[[1]]
for (kind in experiments) {
  previous <- read_npz(paste0("verification/rna/61p_",kind,"_weights.npz"))
  fits <- read61(paste0("match_",kind,".tsv.gz"))
  fits <- fits[fits$assay=="end",]
  weights <- read61(paste0("match_",kind,"_weights.rds"))
  parts <- split(seq_len(nrow(weights)),weights$fit_id)
  current <- ""
  for (k in seq_len(nrow(fits))) {
    spec <- fits[k,]
    tag <- spec$fit_id
    if (spec$mode!=current) {
      current <- spec$mode
      anchor <- eligible_sites(elements,current)$anchor
      profiles <- lapply(normal,relative_signal,anchor=anchor)
      controls <- control_means(relative_signal(end,anchor))
    }
    observed <- weights[parts[[tag]],]
    old <- designs[designs$fit_id==tag,]
    i <- observed$id+1L
    stopifnot(nrow(old)==1L,old$n_a==spec$n_a,old$n_b==spec$n_b,
              all(observed$side==rep(c("a","b"),c(spec$n_a,spec$n_b))))
    ctrl <- if (spec$control_train=="none") NULL else controls[[spec$control_train]][i]
    x <- balance_features(profiles[[spec$train]][i,],technical[i,],ctrl,
                          model_states(spec$classes),spec$context)
    z <- whiten_profiles(x)
    delta <- abs(previous[[tag]]-observed$weight)
    records[[tag]] <- data.frame(fit_id=tag,rows=length(i),cells=length(x),standardized=length(z),
      columns=ncol(x)==old$columns,rank=ncol(z)==old$rank,
      membership=digest(i-1L)==old$indices,raw=digest(x)==old$features,
      transformed=digest(z)==old$standardized,weights=digest(observed$weight)==old$weights,
      steps=spec$iterations==old$iterations,disagreements=sum(delta>0),max_abs=max(delta),
      largest_id=if (any(delta>0)) observed$id[which.max(delta)] else NA_integer_,
      outside=sum(delta>1e-9+1e-9*abs(previous[[tag]])))
  }
  cat(kind,nrow(fits),"designs\n")
}
results <- do.call(rbind,records)
write.table(results,"verification/rna/61p_designs.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(colSums(results[c("rows","cells","standardized","disagreements","outside")]))
print(colSums(!results[c("columns","rank","membership","raw","transformed","weights","steps")]))
stopifnot(all(results$membership & results$columns & results$rank & results$raw & results$transformed &
              results$steps),sum(results$outside)==0L)
