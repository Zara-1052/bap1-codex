# 29_position/section_29ps12_pair_switches.R
# When ranking changes the locations, which member of the pair moves?
# Unit    a selected high and low block and its validation gap under a second exposure scale
# Inputs  29ps09 full positive pool and 29ps10 common positions with weights
# Outputs 29_position/tables/exposure/ position_components held measurements, agreement and per-gene switches
# From research/R in mariner_env run
# Rscript 29_position/section_29ps12_pair_switches.R

library(data.table)
setDTthreads(1L)
source("29_position/scale_selection.R")
out <- scale_root
positive <- readRDS(file.path(out,"positive_blocks.rds"))
table <- fread(paste0(scale_file(),"pairs.tsv.gz"),dec=".")
plans <- k36_roles()

# 29ps12.1  Hold the actual selected positions fixed and change only the ruler ----
# The scores use the rank population of 1,450 genes. Selection
# and validation use 1,449 genes. Test whether each gap remains
# positive in a disjoint sample pair using each of the three scales.
choices <- validation <- list()
for (label in scales) {
  z <- table[method==label][order(split,id)]
  h <- match(z$high,positive$d$block)
  l <- match(z$low,positive$d$block)
  stopifnot(!anyNA(h),!anyNA(l),all(positive$d$id[h]==z$id & positive$d$id[l]==z$id),
        !anyDuplicated(z,by=c("split","id")),nrow(z)==36L*1449L,abs(sum(z$weight)/36-1)<1e-10)
  choices[[label]] <- z
  for (scale in scales) {
    y <- positive$measurements[[scale]]
    change <- y[,7:12]-y[,1:6]
    for (j in seq_along(plans)) {
      use <- which(z$split==j-1L)
      upper <- h[use]
      lower <- l[use]
      plan <- plans[[j]]
      gap <- function(x,ids) rowMeans(x[upper,ids])-rowMeans(x[lower,ids])
      selected <- gap(change,plan$selected)
      control <- gap(y,plan$control)
      check <- gap(change,plan$checked)
      w <- z$weight[use]
      if (scale==label) stopifnot(max(abs(check-z$held_gap[use]))<1e-9,min(selected)>0,
                                  abs(sum(w*control))<1e-7)
      direction <- rounded_change(check)
      validation[[length(validation)+1L]] <- data.table(method=label,scale=scale,split=j-1L,
            selected=sum(w*selected),control=sum(w*control),verified=sum(w*check),
            n_positive=sum(direction>0),n_opposite=sum(direction<0),n=length(w),
            weighted_positive=sum(w*(direction>0)),weighted_opposite=sum(w*(direction<0)))
    }
  }
}
check <- rbindlist(validation)
print(check[,.(assigned=mean(selected),verified=mean(verified),positive=mean(weighted_positive)),
               by=.(method,scale)])
write_precise(check,file.path(out,"position_components_held.tsv"))

# 29ps12.2  A reversal has both endpoints swapped ----
# Keep this distinct from choosing two other positions.
# Record both sets of masses because refitting the same
# orientation model can also change a gene's weight.
base <- choices$usual
types <- c("same","new_low","new_high","reversed","new_both")
assignments <- summaries <- list()
for (label in c("pure_log","rank")) {
  alternative <- choices[[label]]
  stopifnot(identical(base$id,alternative$id),identical(base$split,alternative$split))
  same_high <- alternative$high==base$high
  same_low <- alternative$low==base$low
  reversed <- alternative$high==base$low & alternative$low==base$high
  status <- fcase(same_high & same_low,"same",same_high,"new_low",same_low,"new_high",
                  reversed,"reversed",default="new_both")
  assignments[[label]] <- data.table(method=label,id=base$id,split=base$split,choice=status,
        old_high=base$high,old_low=base$low,high=alternative$high,low=alternative$low,
        before=base$weight/36,after=alternative$weight/36)
  for (state in types) {
    use <- status==state
    summaries[[length(summaries)+1L]] <- data.table(method=label,choice=state,assignments=sum(use),
        total=length(use),usual_mass=sum(base$weight[use])/36,alternative_mass=sum(alternative$weight[use])/36)
  }
}
summary <- rbindlist(summaries)
print(summary)
write_precise(summary,file.path(out,"position_components_agreement.tsv"))
write_precise(rbindlist(assignments),file.path(out,"pair_changes.tsv.gz"))
saveRDS(assignments,file.path(out,"pair_changes.rds"))
cat("Saved the switches and withheld measurements in",out,"\n")
