# Rscript verification/external/check_59j.R
# Exact binary memberships, covariates, raw input values, model weights,
# decisions and weighted quartiles. The mean reduction order differs in
# R crossprod and source BLAS. Bound it by 2e-11 points or 1e-13 relative.
# Source text has 11 significant digits (at most 5e-11 relative error).
source("verification/core/compare.R")
source("59_masking/rematching.R")
data.table::setDTthreads(1L)
evidence <- "verification/external/59j.tsv"
original <- "../investigations/masking/results"
replay <- "verification/external/iterations/59/rematch"
assignments <- data.frame(sex_folds,direction="gain")
pools <- dna_pools()
grid <- regulatory_grid()
tests <- list()
for (study in c("ub_6","ub_3")) {
  local <- file.path(mask_tables,paste0("rematch_",study,"_"))
  old <- file.path(original,paste0("rematch_",study,"_"))
  played <- file.path(replay,paste0("rematch_",study,"_"))
  raw <- raw_profiles(study)
  from_replay <- function(what) read_parquet(file.path(replay,paste0(study,"_",what,".parquet")))
  all <- readRDS(paste0(local,"eligibility.rds"))
  eligible <- from_replay("all")
  tests[[paste(study,"eligible")]] <- compare_tables(all$eligible,eligible,paste(study,"eligible"))
  model <- from_replay("design")
  terms <- readLines(file.path(replay,paste0(study,"_terms.txt")))
  stopifnot(identical(terms,vapply(all$terms,paste,"",collapse=" ")))
  # Recover the design for every selection, including the zero-weight rows.
  fit <- cursor <- 0L
  for (i in seq_len(nrow(assignments))) {
    t <- normal_panel(grid,assignments[i, ],pools,"55_regulatory/ordered")
    q <- response_groups(t,raw)
    for (setting in raw_comparisons(q,study)) {
      fit <- fit+1L
      take <- cursor+seq_len(sum(setting$use))
      cursor <- max(take)
      reform <- q[setting$use,setting$terms]
      compared <- model[take,seq_along(setting$terms)]
      names(compared) <- setting$terms
      stopifnot(all(q$site[setting$use]==eligible$site[take]),
          all(is.na(as.matrix(model[take,-seq_along(setting$terms),drop=FALSE]))))
      label <- paste(study,"model",fit)
      tests[[label]] <- compare_tables(reform,compared,label)
    }
  }
  stopifnot(cursor==nrow(model),fit==length(terms))
  windows <- rematched_sites(study)
  for (stage in c("old","played")) {
    expected <- read_parquet(paste0(get(stage),"windows.parquet"))
    label <- paste(study,"sites",stage)
    tests[[label]] <- compare_tables(windows,expected,label)
  }
  omit <- readRDS(paste0(local,"omissions.rds"))
  z <- do.call(rbind,lapply(seq_along(omit$values),function(i)
    data.frame(omit$keys[i, ],omit=rownames(omit$values[[i]]),omit$values[[i]],row.names=NULL)))
  keys <- c(names(omit$keys),"omit")
  expected <- from_replay("omissions")
  label <- paste(study,"omissions")
  tests[[label]] <- compare_tables(z,expected,label,keys,setdiff(names(z),keys),2e-11,1e-13)
  for (name in c("assignments","estimates","support")) {
    x <- read_tsv(paste0(local,name,".tsv.gz"))
    selected <- switch(name,assignments=c(rematch_dna,rematch_tracks,prefix_fields(assay_sets(study),read_metrics)),
      estimates=c("value","lo","hi","min_assignment","max_assignment"),
      support=c("ess_case","ess_control","max_weight","overlap_mass","stratum_error","max_standardized","gradient"))
    y <- read_parquet(paste0(played,name,".parquet"))
    keys <- switch(name,estimates=c("scenario","arm","term"),support=c("early","adult","test_sex","scenario"),
                   assignments=c("early","adult","test_sex","scenario","arm"))
    label <- paste(study,name)
    tests[[label]] <- compare_tables(x,y,label,keys,selected,2e-11,1e-13)
    label <- paste(label,"printed")
    display <- read_tsv(paste0(old,name,".tsv.gz"))
    rounded <- c(selected,grep("_p(25|50|75)$",names(x),value=TRUE))
    tests[[label]] <- compare_tables(x,display,label,keys,rounded,2e-11,5.02e-11)
    if (name=="estimates") for (term in c("lo","hi","value")) {
      stopifnot(identical(do.call(paste,x[keys]),do.call(paste,y[keys])))
      a <- x[[term]]
      b <- y[[term]]
      bad <- which((sign(a)!=sign(b)) & (abs(a)>2e-11 | abs(b)>2e-11))
      if (length(bad)) stop("Changed sign at ",do.call(paste,x[keys])[bad[1]])
    }
  }
}
save_comparison(do.call(rbind,tests),evidence)
