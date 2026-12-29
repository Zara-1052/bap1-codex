# Rscript verification/external/check_76c.R
# Exact support, unavailable estimates and every reported measurement
# choice. Permit 2e-11 points for per-chromosome decimal handoff and
# paired differences of resampled regional means. The correction must
# leave all earlier finite estimates and interval endpoints unchanged.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("shared/precision.R")
source("76_tet_controls/technical_effects.R")
data.table::setDTthreads(1L)
archive <- "../investigations/tet_reference/results"
previous <- file.path(control_root,"historical")
keys <- c(technical_keys,"window","signal")
values <- c("estimate","lo","hi")
recorded <- read_tsv(file.path(previous,"technical.tsv.gz"))
updated <- read_tsv(file.path(control_tables,"technical.tsv.gz"))
cases <- read_tsv(file.path(previous,"restored_estimates.tsv"))
excluded <- read_tsv(file.path(previous,"unavailable_signals.tsv.gz"))
result <- list()
originals <- list()
for (tag in c("both","WT1","WT2")) {
  path <- file.path(archive,paste0("technical_",tag,".tsv.gz"))
  originals[[tag]] <- data.frame(control=tag,read_tsv(path))
}
original <- bind_rows(originals)
result$original <- compare_tables(recorded,original,"historic technical",keys,values,2e-11)
old <- filter(recorded,is.finite(estimate))
common <- semi_join(updated,old,by=keys)
new <- anti_join(updated,old,by=keys)
result$identical <- compare_tables(common,old,"finite estimates unaffected",keys)
result$restored <- compare_tables(new[keys],cases[keys],"restored keys",keys)
result$omitted <- compare_tables(anti_join(recorded,updated,by=keys)[keys],
                               excluded[keys],"inapplicable rows",keys)
stopifnot(all(new$signal=="read_weighted"),all(new$support=="pooled"),
          all(new$control=="both"),all(new$weight=="site"))
# Recalculate the missing contrasts directly from the archived pooled
# counts without reindexing, using the subset of the draw matrix for
# the represented chromosomes. 'wt1' is the historical pooled slot.
x <- read_tsv(file.path(archive,"technical_both_by_chrom.tsv.gz"))
x <- filter(x,support=="pooled",weight=="site")
draws <- rbind(observed=rep(1,19),pc_draws())
rates <- function(d,win) {
  a <- d[d$window==win, ]
  stopifnot(!anyDuplicated(a$chrom))
  m <- draws[,match(a$chrom,chromosomes),drop=FALSE]
  ratio <- function(run) {
    numerator <- a[[paste0("reads_",run,"_C")]]
    den <- a[[paste0("reads_",run,"_n")]]
    100*drop(m %*% numerator)/drop(m %*% den)
  }
  ratio("tkBs")-ratio("tkOx")-ratio("wt1Bs")+ratio("wt1Ox")
}
tested <- new
for (k in seq_len(nrow(new))) {
  trial <- new[k, ]
  d <- x[x$mode==trial$mode & x$layer==trial$layer & x$group==trial$group, ]
  y <- if (trial$window=="spatial") rates(d,"core")-rates(d,"flank") else rates(d,trial$window)
  ci <- if (trial$blocks<10L) c(NA,NA) else quantile(y[-1],c(.025,.975),na.rm=TRUE,names=FALSE)
  tested[k,values] <- as.list(c(y[1],ci))
}
write_precise(tested,"verification/external/76c_direct.tsv")
result$direct <- compare_tables(new,tested,"independent read totals",keys,values,2e-11)
# Locate and preserve differences in the first calculation. The
# original code changed matrix width when omitting all-missing fields.
# The next isolated discrepancy used identical draws with different
# neighboring columns passed to the multi-column quantile routine.
changes <- list()
for (variant in c("width","quantile")) {
  folder <- file.path("verification/external/iterations",paste0("76_",variant))
  a <- read_tsv(file.path(folder,"historical.tsv.gz"))
  b <- read_tsv(file.path(folder,"primary.tsv.gz"))
  both <- inner_join(filter(a,is.finite(estimate)),b,by=keys,suffix=c("_old","_new"),
                    relationship="one-to-one")
  stopifnot(all(both$estimate_old==both$estimate_new),
       identical(sign(both$lo_old),sign(both$lo_new)),identical(sign(both$hi_old),sign(both$hi_new)))
  changes[[variant]] <- both %>% filter(lo_old!=lo_new | hi_old!=hi_new) %>% mutate(stage=variant)
}
write_precise(bind_rows(changes),"verification/external/76c_numerical.tsv")
print(vapply(changes,nrow,0L))
print(count(new,layer,mode))
print(filter(new,is.finite(lo),lo*hi>0))
save_comparison(do.call(rbind,result),"verification/external/76c.tsv")
