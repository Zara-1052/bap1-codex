# Rscript verification/external/check_58df.R
# Exact memberships, sample order, eligibility, units, sign decisions and
# counts. As in 57c, condition numbers below 1e4 and full QR comparisons
# justify a 1e-9 limit on normal-equation fits and intervals. The historical
# text adds 5.1e-12 relative (12 digits). Allow 1e-10 between QR fits.
source("verification/core/compare.R")
source("58_evoc/chemical_models.R")
data.table::setDTthreads(1L)
old <- "../investigations/evoc_strands/results"
replay <- "verification/external/iterations/58/fits"
tests <- list()
read_here <- function(f) read_tsv(file.path(evoc_tables,f))
jobs <- chemical_assignments()
index <- read_here("fit_index.tsv")
tests$index <- compare_tables(index,file.path(old,"fit_index.tsv"),"index")
f <- readRDS(file.path(evoc_tables,"chromosome_fits.rds"))
original <- read_npz(file.path(old,"chromosome_fits.npz"))
stopifnot(identical(as.integer(dim(f)),as.integer(dim(original$fits))),
  all(dimnames(f)$contrast==original$contrasts),all(dimnames(f)$term==original$terms),
  all(dimnames(f)$field==original$fields),all(dimnames(f)$model==paste(index$group,index$rule)),
  identical(names(jobs),dimnames(f)$assignment))
# Index the maximum discrepancy on all six axes without reshaping
# four million cells into a table of repeated identifiers.
errors <- abs(f-original$fits)
stopifnot(all(is.finite(errors)))
full <- do.call(rbind,lapply(seq_len(dim(f)[1]),function(i) {
  e <- errors[i, , , , , ]
  location <- arrayInd(which.max(e),dim(e))
  key <- paste(vapply(seq_along(dim(e)),function(j) dimnames(e)[[j]][location[j]],""),collapse="|")
  data.frame(group=index$group[i],rule=index$rule[i],cells=length(e),changed=sum(e!=0),
             failed=sum(e>1e-9),largest=max(e),at=key)
}))
write_precise(full,"verification/external/58e_fits.tsv")
stopifnot(all(full$failed==0))
cat(length(f),"fit entries, maximum error",max(errors),"\n")
# For each fit use the actual order of selected site IDs, not counts.
counts <- evoc_arrays()
depth <- counts[, ,3, ]+counts[, ,4, ]
each <- pmin(depth[,1, ],depth[,2, ])
minimum <- Reduce(pmin,as.data.frame(each))
panel <- evoc_panel()
s <- read_here("measurements.tsv.gz")
id <- c("group","screen","sex","rule","sample")
one <- unique(s[id])
sets <- lapply(jobs,function(a) screen_sites(panel,a$screen))
held <- lapply(jobs,function(a) Reduce(pmin,as.data.frame(each[,a$test])))
one$membership <- vapply(seq_len(nrow(one)),function(i) {
  q <- one[i, ]
  key <- paste0(q$screen,q$sex)
  take <- eligible_strands(sets[[key]][[q$group]],q$rule,q$sample,each,held[[key]],minimum)
  digest::digest(writeBin(as.integer(take-1L),raw(),size=4L,endian="little"),algo="sha256",serialize=FALSE)
},"")
keys <- c(id,"field")
continuous <- c("depth_mean","depth_median",strand_outputs)
tests$measure <- compare_tables(s,file.path(old,"measurements.tsv.gz"),"measurements text",keys,
                             continuous,1e-9,5.1e-12)
s$membership <- one$membership[match(do.call(paste,s[id]),do.call(paste,one[id]))]
tests$sites <- compare_tables(s,read_parquet(file.path(replay,"measurements.parquet")),
                             "measurements",keys,continuous,1e-9)
z <- read_here("estimates.tsv.gz")
labels <- c("group","rule","contrast","term","field")
values <- c("value","lo","hi","screen_min","screen_max",pair_labels,"pool_lo","pool_hi")
ref <- read_parquet(file.path(replay,"estimates.parquet"))
tests$estimates <- compare_tables(z,ref,"estimates",labels,values,1e-9)
tests$printed <- compare_tables(z,file.path(old,"estimates.tsv.gz"),"estimates text",labels,
                              values,1e-9,5.1e-12)
stopifnot(identical(do.call(paste,z[labels]),do.call(paste,ref[labels])))
for (name in c("value","lo","hi","pool_lo","pool_hi")) {
  # Age contrasts have no single pool assignment. A missing numeric
  # endpoint is NaN in the binary replay and NA in the printed table.
  a <- z[[name]]
  b <- ref[[name]]
  cat(name,"absent",sum(is.na(a)),"NaN in replay",sum(is.nan(b)),"\n")
  stopifnot(identical(is.na(a),is.na(b)),identical(sign(a[!is.na(a)]),sign(b[!is.na(b)])))
}
q <- read_here("independent_fits.tsv")
tests$QR <- compare_tables(q,file.path(old,"independent_fits.tsv"),"QR",keys,
                            c("constant",strand_terms[-1]),1e-10)
q$intercept <- q$constant
i <- match(do.call(paste,q[keys]),do.call(paste,s[keys]))
stopifnot(length(i)==384,!anyNA(i),!anyDuplicated(i))
fields <- c(keys,"available",strand_terms)
tests$estimator <- compare_tables(q[fields],s[i,fields],"QR vs normal equations",keys,strand_terms,1e-9)
effects <- read_here("reconciled_effects.tsv")
id <- c("rule","field","contrast")
tests$reconcile <- compare_tables(effects,file.path(old,"reconciled_effects.tsv"),
                                   "reconciled",id,strand_terms,1e-10)
long <- do.call(rbind,lapply(strand_terms,function(term) data.frame(effects[id],term,value=effects[[term]])))
id <- c(id,"term")
gain <- z[z$group=="gain",c(id,"value")]
ix <- match(do.call(paste,long[id]),do.call(paste,gain[id]))
stopifnot(!anyNA(ix),!anyDuplicated(ix),length(ix)==420L)
tests$effects <- compare_tables(long,gain[ix, ],"QR contrasts",id,"value",1e-9)
save_comparison(do.call(rbind,tests),"verification/external/58df.tsv")
