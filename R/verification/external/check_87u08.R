# Rscript verification/external/check_87u08.R
# An independent objective uses ordinary R powers and sums and the
# same bounded Brent minimizer. Relative convergence is about sqrt(eps).
# Allow 5e-8 on fitted p and 2e-7 on its log2 consequences. Require
# endpoints (including a uniform floor) and every training group exactly.
source("verification/external/limit_compare.R")
x <- readRDS(file.path(limit_tables,"training_sets.rds"))
previous <- read_npz(file.path(capture,"training.npz"))
checks <- list()
for (d in names(x)) {
  s <- x[[d]]
  checks[[d]] <- compare_tables(data.frame(row=s$rows-1L),data.frame(row=previous[[d]]),d)
  for (date in names(s$groups)) {
    key <- paste(d,s$age[date],date,sep="_")
    checks[[key]] <- compare_tables(data.frame(bin=s$groups[[date]]-1L),data.frame(bin=previous[[key]]),key)
  }
}
keys <- c("age","date","curve","clearance","fit")
a <- limits_table("training")
b <- read_parquet(file.path(capture,"training.parquet"))
key <- profile_keys
j <- match(key(a,keys),key(b,keys))
stopifnot(all((a$parameter==1)==(b$parameter[j]==1)),all((a$parameter==0)==(b$parameter[j]==0)))

# At p=1 both models transform x to x/scale. The high and low
# means acquire exactly the same multiplier. Any predicted log
# change is zero by cancellation. Keep all floating-point sign
# differences and require exact agreement off this identity.
folds <- limits_table("transfer")
overall <- setdiff(c(keys,"target"),"date")
identity <- tapply(folds$parameter==1,key(folds,overall),all)
differences <- list()
for (name in c("transfer","transfer_summary")) {
  now <- limits_table(name)
  before <- read_parquet(file.path(capture,paste0(name,".parquet")))
  individual <- name=="transfer"
  names_used <- if (individual) c(keys,"target") else overall
  j <- match(key(now,names_used),key(before,names_used))
  stopifnot(!anyNA(j))
  is_identity <- if (individual) now$parameter==1 else identity[key(now,overall)]
  old <- before$pred_delta[j]
  current <- now$pred_delta
  changed <- sign(old)!=sign(current)
  stopifnot(all(is_identity[changed]),max(abs(old[is_identity]))<2e-13,
            max(abs(current[is_identity]))<2e-13)
  d <- data.frame(level=name,now[,names_used],old,current,is_identity=unname(is_identity),changed)
  d$date <- if (individual) as.character(d$date) else "all"
  differences[[name]] <- d[d$is_identity,c("level",keys,"target","old","current","is_identity","changed")]
  cat(name,sum(changed),"roundoff sign changes, all at p = 1. Largest magnitude",
      max(abs(c(old,current)[rep(is_identity,2)])),"log2 units\n")
}
write_precise(do.call(rbind,differences),"verification/external/87u08_identities.tsv")
checks$fit <- check_profile("training",keys,atol=5e-8)
checks$pred <- check_profile("transfer",c(keys,"target"),atol=2e-7)
checks$summary <- check_profile("transfer_summary",c(setdiff(keys,"date"),"target"),atol=2e-7)
save_comparison(do.call(rbind,checks),"verification/external/87u08.tsv")
