# Rscript verification/external/check_48lm.R
# Exact memberships, skip decisions, group counts and threshold outcomes.
# Allow 1e-9 absolute for weighted reductions and 12-digit release rounding
# at 5.1e-12 relative. Compare weight arrays separately before interpreting.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
root <- "48_nsd/tables"
old <- "../investigations/nsd_check/results"
z <- read_npz("verification/external/48l_replay/decisions.npz")
fit <- readRDS(file.path(root,"comparisons.rds"))
stopifnot(identical(z$labels,names(fit)))
differences <- list()
for (i in seq_along(fit)) for (arm in c("left","right")) {
  code <- paste(i,arm,sep="_")
  sites <- z[[paste0(code,"_sites")]]
  weights <- z[[paste0(code,"_weights")]]
  omit <- z[[paste0(code,"_omitted")]]
  current <- fit[[i]][[arm]]
  deleted <- fit[[i]]$omitted[,arm]
  stopifnot(nrow(current)==length(sites),all(sites==current$site),all(sign(omit)==sign(deleted)))
  differences[[code]] <- data.frame(contrast=names(fit)[i],arm,sites=length(sites),
       max_weight_error=max(abs(current$weight-weights)),max_omit_error=max(abs(deleted-omit)))
}
errors <- do.call(rbind,differences)
write_precise(errors,"verification/external/48l_weights.tsv")
print(summary(errors[3:5]))
stopifnot(max(errors$max_weight_error)<1e-12,max(errors$max_omit_error)<1e-9)
checks <- list()
for (tag in c("groups","arms","contrasts","support","verification")) {
  file <- paste0(tag,".tsv")
  a <- read_tsv(file.path(root,file))
  b <- read_tsv(file.path(old,file))
  keys <- switch(tag,groups=c("fold","direction","support","label"),support=c("fold","direction","label"),
       verification=c("chrom","start"),c("fold","direction","support","model","left","right",if (tag=="arms") "side"))
  stopifnot(!anyDuplicated(a[keys]),!anyDuplicated(b[keys]))
  discrete <- c(keys,"windows","label","dyads","score_lower","score_equal","score_higher",
                  "left_windows","right_windows","left_dyads","right_dyads")
  decimal <- if (tag %in% c("support","verification")) character() else setdiff(names(b),discrete)
  for (k in intersect(c("change_raw","lo","hi","omit_min","omit_max","change_binary","adverse_low","adverse_high"),decimal)) {
    a[[paste0(k,"_sign")]] <- sign(a[[k]])
    b[[paste0(k,"_sign")]] <- sign(b[[k]])
  }
  checks[[tag]] <- compare_tables(a,b,tag,keys,decimal,1e-9,5.1e-12)
}
save_comparison(do.call(rbind,checks),"verification/external/48lm.tsv")
