# 82_spatial_matches/section_82i_pilot_comparisons.R
# Do the four male pilot mice also show the CAC response in the flanks?
# Unit: a pair or quartet sharing cytosines with the combined adult tracks.
# Inputs: 81f site sums, 82d fitted masses and 82e transferred masses.
# Outputs: 82_spatial_matches/tables/{average_weights.rds,pilot.tsv.gz,pilot_interactions.tsv}
# Working directory: research/R
# Rscript 82_spatial_matches/section_82i_pilot_comparisons.R

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
source("82_spatial_matches/matched_weights.R")
source("81_joint_sites/pilot_positions.R")
setDTthreads(1L)
panel <- read_panel_map()
date_weights <- as.data.table(balance_results("w",c("main","distal")))
previous <- as.data.table(readRDS(file.path(match_tables,"earlier_weights.rds")))
groups <- c(model_keys,"group")
ids <- c(groups,"row")

# 1. The four pilots are individual mice. Dates selected the peaks,
# not a pilot pair, so combine each peak's weight across all its
# assignments. Missing selections contribute zero to the average.
a <- date_weights[,.(weight=sum(w)/48),by=ids]
b <- previous[,.(weight=sum(w)/8),by=ids]
setorderv(a,ids)
setorderv(b,ids)
weights <- rbind(a,b)
weights[,key:=.GRP,by=groups]
labels <- as.data.frame(weights[!duplicated(key),..groups])
mass <- sparseMatrix(i=weights$key,j=match(weights$row,panel$row),x=weights$weight,
                     dims=c(nrow(labels),nrow(panel)))
stopifnot(max(abs(Matrix::rowSums(mass)-1))<1e-8)
saveRDS(list(labels=labels,weight=mass,row=panel$row),file.path(match_tables,"average_weights.rds"))
print(head(labels))

# 2. Check one comparison. Count the shared positions first, then
# average over mice within genotype on the same positions. Keep the
# source's single-precision mean when both pilots contribute.
pilot <- rbindlist(lapply(autosomes,function(chr) readRDS(file.path(pilot_directory,paste0(chr,".rds")))))
setkey(pilot,context,pair,method,zone)
q <- pilot[.("CAC","02","emseq","mid")]
print(head(q[n>0,.(row,n,ctrl_3139,mut_3391,deep_ctrl,deep_mut)]))
one_comparison <- function(x) {
  query <- x[1,.(context,pair,method,zone)]
  mice <- pilot_pairs[[query$pair]]
  z <- x[match(panel$row,x$row)]
  stopifnot(identical(z$row,panel$row),nrow(x)==nrow(z))
  pilot_total <- function(j) {
    columns <- pilot_ids[j]
    float32(rowMeans(z[,..columns]))
  }
  ctrl <- pilot_total(mice[mice<=2L])
  mut <- pilot_total(mice[mice>2L])
  raw <- cbind(ctrl,mut,z$deep_ctrl,z$deep_mut)
  n <- z$n
  stopifnot(all(is.finite(raw)),min(raw)>=0,all(raw<=n))
  # Equal gives each represented interval its original contribution.
  # Sites multiplies this contribution by its cytosine count.
  available <- n>0
  retained <- drop(as.matrix(mass%*%as.numeric(available)))
  count <- drop(as.matrix(mass%*%n))
  stopifnot(min(retained)>0,min(count)>0)
  estimates <- list(equal=as.matrix(mass%*%(raw*ifelse(available,100/n,0)))/retained,
                    sites=100*as.matrix(mass%*%raw)/count)
  lapply(names(estimates),function(rule) {
    y <- estimates[[rule]]
    data.frame(labels,as.data.frame(query),estimator=rule,weight_retained=retained,points=count,
            control=y[,1],mutant=y[,2],diff=y[,2]-y[,1],
            deep_control=y[,3],deep_mutant=y[,4],deep_diff=y[,4]-y[,3],row.names=NULL)
  })
}
print(one_comparison(q)[[1]][1:3, ])

# 3. Compare all four possible pairings and the quartet. Only 02
# and 13 respect the original adult stratum. The pilot mice also
# appear among adult deep-assay contributors.
subsets <- split(pilot,by=c("context","pair","method","zone"),keep.by=TRUE)
parts <- lapply(subsets,function(x) rbindlist(one_comparison(x)))
result <- rbindlist(parts)
write_precise(result,file.path(match_tables,"pilot.tsv.gz"))
full <- result[mask=="main" & spec=="group" & model=="control"]
full[,sign:=ifelse(group %in% c("U","A"),-1,1)]
interaction <- full[,.(interaction=sum(sign*diff),deep_interaction=sum(sign*deep_diff)),
                    by=.(context,pair,method,zone,estimator)]
print(interaction[context=="CAC" & zone=="mid"])
write_precise(interaction,file.path(match_tables,"pilot_interactions.tsv"))
cat(nrow(result),"comparisons and",nrow(interaction),"interactions in",match_tables,"\n")
