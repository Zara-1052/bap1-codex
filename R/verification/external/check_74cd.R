# Rscript verification/external/check_74cd.R
# All counts, exclusions, blocked intervals, support codes and bin
# eligibility exact. Allow 2e-10 points in totals divided by counts,
# including per-site fraction reduction and subsequent resampling.
# Quantify zero crossings separately and check all 1e-6 decisions.
source("verification/core/compare.R")
source("74_tet_reads/matched_strata.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
ref <- read_tsv("../investigations/tet_reference/results/direct_contrasts.tsv.gz")
fresh <- read_tsv(file.path(direct_tables,"direct_contrasts.tsv.gz"))
old <- read_tsv(file.path(direct_root,"historical/stratum_contrasts.tsv.gz"))
prior <- dplyr::bind_rows(fresh[fresh$kind=="position", ],old)
keys <- c("mode","kind","support","group","window","subtract","contrast","mark")
values <- c("value","lo","hi")
results <- list()
for (type in c("position","stratum")) {
  results[[type]] <- compare_tables(prior[prior$kind==type, ],ref[ref$kind==type, ],
                               type,keys,values,2e-10)
}
# The correction is unique for a single stratum. The support is the
# minimum actual count, also inside every derived contrast. Obtain
# that number directly from archived count columns, without using
# the R matching function or replayed effective-size computation.
check <- ref
simple <- ref$kind=="stratum" & startsWith(ref$support,"none_")
base <- simple & ref$subtract=="none" & ref$window!="coreMinusFlank" &
                                   ref$contrast=="vs_mean" & ref$mark=="h"
en <- ref[base, ]
base_n <- do.call(pmin,en[pc_channels])
id <- paste(en$mode,en$support,en$group,en$window)
stopifnot(!anyDuplicated(id),all(en$retained_bins==1))
v <- ref[simple, ]
direct <- function(group,window) {
  k <- paste(v$mode,v$support,group,window)
  base_n[match(k,id)]
}
count <- function(group) {
  spatial <- v$window=="coreMinusFlank"
  ifelse(spatial,pmin(direct(group,"core"),direct(group,"flank")),direct(group,v$window))
}
new_n <- count(v$group)
check$n[simple] <- ifelse(v$subtract=="none",new_n,pmin(new_n,count(v$subtract)))
stopifnot(!anyNA(check$n),all((check$n-ref$n) %in% 0:1),all((check$n>=50L)==(ref$n>=50L)))
results$corrected <- compare_tables(fresh,check,"corrected count and estimates",keys,values,2e-10)
changed <- read_tsv(file.path(direct_root,"historical/count_changes.tsv.gz"))
want <- check[check$n!=ref$n,keys]
want$n_corrected <- check$n[check$n!=ref$n]
want$n_original <- ref$n[check$n!=ref$n]
results$effects <- compare_tables(changed[names(want)],want,"all changed counts",keys)
diff <- dplyr::inner_join(ref,prior,by=keys,suffix=c("_ref","_new"),relationship="one-to-one")
threshold <- function(v) as.integer(v>1e-6)-as.integer(v< -1e-6)
for (field in values) {
  a <- diff[[paste0(field,"_ref")]]
  b <- diff[[paste0(field,"_new")]]
  stopifnot(identical(threshold(a),threshold(b)))
  diff[[paste0(field,"_cross")]] <- is.finite(a) & is.finite(b) & sign(a)!=sign(b)
}
cross <- diff[diff$value_cross|diff$lo_cross|diff$hi_cross,c(keys,"value_ref","value_new","lo_ref","lo_new","hi_ref","hi_new")]
write_precise(cross,"verification/external/74cd_near_zero.tsv")
cat(nrow(cross),"records change sign near zero,",nrow(want),"reported counts corrected\n")
save_comparison(do.call(rbind,results),"verification/external/74cd.tsv")
