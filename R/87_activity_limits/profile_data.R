# 87_activity_limits/profile_data.R
# This panel uses the same row keys, fragment filters and P12/adult
# libraries as 87t. A control arm is a laboratory split, not an age.
source("87_activity_history/history_counts.R")
source("87_activity_history/history_groups.R")
source("87_activity_history/age_effects.R")
limit_root <- "87_activity_limits"
limit_tables <- file.path(limit_root,"tables")
ages <- c("P12","adult")
read_profiles <- function() {
  x <- load_history("matrix")
  m <- read.delim(file.path(history_tables,"libraries.tsv"))
  weights <- load_history("history_groups")
  stopifnot(!anyDuplicated(m$sample),!anyDuplicated(x[c("panel","source_index")]),
            all(m$sample %in% names(x)),nrow(x)==nrow(weights$pairs[[1]]))
  list(sites=x,libraries=m,groups=weights)
}
control_arm <- function(m) as.integer(ifelse(m$age=="P12",m$date=="2024-12-06",startsWith(m$date,"2025")))
outside_extended_cre <- function(x) !(x$chrom=="chr8" & x$center>=30000000-10000 & x$center<72000000+10000)
# Columns always match the row order of one explicit sample table.
fragments <- function(x,m,outer=FALSE) {
  columns <- if (outer) paste0(m$sample,"_outer") else m$sample
  y <- as.matrix(x[columns])
  colnames(y) <- m$sample
  storage.mode(y) <- "double"
  y
}
profile_cpm <- function(x,m,outer=FALSE) sweep(1e6*fragments(x,m,outer),2,m$total,"/")
contrast <- function(y,m) {
  design <- history_design(m$genotype=="mut",m$date)
  with_interval(coefficient(y,design))
}
group_ratio <- function(y,w) {
  means <- crossprod(w,y)
  log2(means[1,]/means[2,])
}
rank_bins <- function(x,n=10L) {
  percentile <- rank(x,ties.method="average")/length(x)
  as.integer(pmax(1,pmin(n,ceiling(n*percentile))))
}
