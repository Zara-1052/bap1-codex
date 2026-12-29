# 29_sides/section_29s07_individual_summits.R
# At a nominated site, does the H3K36me2 direction repeat in two other pairs?
# Unit    one individual summit in a top-quartile, locally balanced split, before averaging orientations
# Inputs  29s01 side panel and 29s02 local selection fits
# Outputs 29_sides/tables/ side_nomination.tsv.gz at full precision and the historical 10-digit export
# From research/R in mariner_env run
# Rscript 29_sides/section_29s07_individual_summits.R

library(data.table)
setDTthreads(1L)
source("29_sides/side_selection.R")
out <- side_root
d <- side_sites()
k36 <- side_k36()
roles <- k36_roles()
audit <- fread(file.path(out,"side_support.tsv.gz"))[driver=="k36me2" & model=="local" & frac==.25]
pair_numbers <- function(x) paste(x,collapse=",")

# 29s07.1  Identify the worked example by its three disjoint roles ----
# These are one-based library pair numbers. Every one of the 36
# allocations contributes, including the example.
example <- which(vapply(roles,function(x) identical(x$selected,c(2L,5L)) &&
   identical(x$control,c(3L,6L)) && identical(x$checked,c(1L,4L)),TRUE))
stopifnot(length(example)==1L)
print(roles[[example]])

# 29s07.2  Sign the held H3K36me2 change by the initial nomination ----
# The selected magnitude is nonnegative. The independent change can
# disagree. Retain the site's original split weight before any subset
# for later confirmation or for a particular outcome.
records <- list()
for (band in bands) {
  splits <- k36_splits(k36[[band]])
  for (j in seq_along(splits)) {
    z <- splits[[j]]
    fit <- nominate_flanks(d,"k36me2",band,"local",.25,z)
    i <- fit$pick$index
    orientation <- sign(z$score[i])
    previous <- audit[region==band & split==j-1L]
    fields <- c("cut","score","holdout","adult","early")
    stopifnot(fit$audit$supported,previous$supported,nrow(previous)==1L,
       all(abs(as.matrix(previous[,..fields])-as.matrix(fit$audit[,..fields]))<=1e-7),
       identical(i,which(abs(z$score)>=fit$audit$cut)),all(orientation!=0))
    role <- roles[[j]]
    records[[length(records)+1L]] <- cbind(d[i,.(landmark,chrom,center,held,relative_new)],
         data.table(region=band,split=j-1L,example=j==example,
           select=pair_numbers(role$selected),balance=pair_numbers(role$control),
           verify=pair_numbers(role$checked),orientation=as.integer(orientation),
           weight=fit$pick$weight/2,chosen=z$score[i]*orientation,validation=z$verify[i]*orientation))
  }
}
nominations <- rbindlist(records)
print(nominations[,.(sites=.N,confirmed=sum(validation>0)),by=.(region,example)])
print(head(nominations[region=="outer" & example==TRUE],3L))
write_precise(nominations,file.path(out,"side_nomination.tsv.gz"))
write_precise(nominations,file.path(out,"side_nomination_10g.tsv.gz"),digits=10L)
cat("Saved",nrow(nominations),"site nominations in",out,"\n")
