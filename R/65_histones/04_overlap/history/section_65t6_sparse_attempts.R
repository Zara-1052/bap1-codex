# 65_histones/04_overlap/history/section_65t6_sparse_attempts.R
# Historical reconstruction. Why were four rows reduced to counts only?
# Unit    One tested response in a sparse group or an affected summit sensitivity.
# Inputs  65t2 links, 65t3 effects, 65t5 context and 10,000 shared draws.
# Outputs 65_histones/04_overlap/history/{first_context,broad_effects,
#         earlier_context,failed_filters,empty_strata}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/history/section_65t6_sparse_attempts.R

source("31_panels/panel_intervals.R")
source("65_histones/04_overlap/overlap_effects.R")
source("shared/precision.R")
folder <- "65_histones/04_overlap/tables"
out <- "65_histones/04_overlap/history"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
links <- readRDS(file.path(folder,"links.rds"))$tables
marks <- readRDS(file.path(folder,"control_marks.rds"))
weights <- readRDS(file.path(folder,"bootstrap.rds"))
effects <- read.delim(file.path(folder,"effects.tsv"))
current <- read.delim(file.path(folder,"context.tsv"))
matched <- grep("^matched_",names(current),value=TRUE)

# 1. The original chromosome-by-width reference was empty in both
# dual-mark groups. Allow the undefined result through for inspection.
first <- current
first$status <- NULL
strata <- list()
for (i in which(first$context=="both")) {
  target <- first$target[i]
  direction <- first$direction[i]
  d <- population(links[[paste0("development_full_Dev_",target)]],"all")
  both <- hits(d,marks$ac) & hits(d,marks$me3)
  d <- d[both,]
  hit <- if (direction=="up") d$gain else d$loss
  fit <- effect(d,d$label==direction,hit,width_strata(d),weights,allow_sparse=TRUE)
  first[i,names(fit$summary)] <- fit$summary
  strata[[i]] <- data.frame(target,direction,empty_draws=fit$empty_draws,fit$strata)
}
print(subset(first,context=="both"))
write_precise(first,file.path(out,"first_context.tsv"))
write_precise(do.call(rbind,strata),file.path(out,"empty_strata.tsv"))

# 2. The second attempt dropped the width calculation for every
# group below 100. Eight otherwise estimable rows disappeared from
# the completeness check, all in the same 77-pair summit population.
broad <- effects
small <- broad$n+broad$ref_n<100
print(broad[small,c("geometry","population","query","target","direction","response","matched_n")])
broad[small,matched] <- NA
write_precise(broad,file.path(out,"broad_effects.tsv"))

# 3. Restrict the change to the intended dual-mark group. Initially
# the corrected width rule left a nonzero pseudo-odds contrast when
# neither group had any hits. The final release shows only counts.
earlier <- first
earlier[earlier$context=="both",matched] <- NA
write_precise(earlier,file.path(out,"earlier_context.tsv"))
diagnostics <- data.frame(version=c("first","broad","context_only","final"),
       failed_table=c("context","effects",NA,NA),
       lost_width_estimates=c(sum(!is.finite(first$matched_difference_pp)),sum(small),4L,4L),
       unexpected_missing_summit=c(0L,sum(small),0L,0L),
       retained_dual_odds=c(4L,4L,4L,sum(is.finite(current$log2OR[current$context=="both"]))))
print(diagnostics)
write_precise(diagnostics,file.path(out,"failed_filters.tsv"))
cat("Saved the superseded sparse decisions in",out,"\n")
