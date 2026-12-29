# 29_sides/section_29s03_me3_by_age.R
# Does the nominated side differ in H3K27me3 more in adults than at P12?
# Unit    one within-library contrast of nominated versus opposite flanks, measured at each distance
# Inputs  29s02 pooled orientations, 29i03 H3K27me3 tracks, 29a8 and 29h03 library order
# Outputs 29_sides/tables/ side_libraries.tsv.gz and side_effects.tsv
# From research/R in mariner_env run
# Rscript 29_sides/section_29s03_me3_by_age.R

library(data.table)
setDTthreads(1L)
source("29_sides/flank_panels.R")
out <- side_root
d <- side_key()
panel <- side_plot(d)
weights <- fread(file.path(out,"side_weights.tsv.gz"))
groups <- c("driver","region","model","frac")
sets <- split(weights,by=groups,sorted=FALSE)

# 29s03.1  Inspect one library before measuring a genotype contrast ----
# A summit with mass on both orientations contributes to each side.
# Exchanging the orientation weights gives the opposite-side mean.
# For the mean log contrast only, add one plotted unit before log2.
side_signal <- function(left,right,w) {
  a <- w$left
  b <- w$right
  upper <- colSums(a*left+b*right)
  lower <- colSums(b*left+a*right)
  stopifnot(min(upper,lower)>0)
  data.table(upper=upper,lower=lower,ratio=log2(upper/lower),
     meanlog=colSums((a-b)*(log2(1+left)-log2(1+right))))
}
outer <- weights[driver=="k36me2" & region=="outer" & model=="local" & frac==.25]
example <- panel$values$outer
stopifnot(identical(outer$landmark,d$landmark))
print(cbind(track=panel$ids,side_signal(example$left,example$right,outer)))

# 29s03.2  Keep selection distance and measurement distance separate ----
# A location-specific change should weaken outside the nominated
# segment. First measure every segment at the same set of weights.
# Four controls then four mutants enter each age in verified order.
estimates <- libraries <- list()
for (w in sets) {
  stopifnot(identical(w$landmark,d$landmark))
  for (band in bands) {
    y <- panel$values[[band]]
    z <- side_signal(y$left,y$right,w)
    for (quantity in c("ratio","meanlog")) {
      key <- cbind(w[1L,..groups],where=band,measure=quantity)
      values <- z[[quantity]]
      libraries[[length(libraries)+1L]] <- cbind(key,data.table(age=rep(age_labels,each=8L),
        track=panel$ids,upper=z$upper,lower=z$lower,readout=values))

      # 29s03.3  Test adult minus P12 on the mutant-minus-control differences ----
      # Pair libraries within age. The change with age uses independent
      # group variances. Keep the alternative unpaired limits as well.
      estimates[[length(estimates)+1L]] <- cbind(key,age_effect(values[1:8],values[9:16]))
    }
  }
}
effects <- rbindlist(estimates)
print(effects[measure=="ratio" & model=="local" & frac==.25 & region==where,
              .(driver,region,early,adult,interaction,low,high)])
write_precise(rbindlist(libraries),file.path(out,"side_libraries.tsv.gz"))
write_precise(effects,file.path(out,"side_effects.tsv"))
cat("Saved",nrow(effects),"age comparisons in",out,"\n")
