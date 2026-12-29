# 46_ring_dna/section_46s_paired_weights.R
# How different is the writer contrast in active chromatin?
# Unit: two disjoint evaluation halves at the same matched summits.
# Inputs: 46r both branches and the 46o unweighted interaction.
# Outputs: 46_ring_dna/tables/paired_weights.tsv.gz and the release-precision check.
# Working directory: research/R
# Rscript 46_ring_dna/section_46s_paired_weights.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "46_ring_dna/tables"
read_pairs <- function(name) data.table::fread(file.path(tables,paste0(name,".tsv.gz")),
                                                na.strings="NA",data.table=FALSE)
splits <- read_pairs("weights_omissions")
refits <- read_pairs("refit_chromosomes")
direct <- read_pairs("group_interaction")
chromosomes <- paste0("chr",1:19)

# 1. Keep an activity comparison only if both halves have common support.
# Select B1 to evaluate B2, then exchange those roles. These reuse the
# same loci and are averaged inside each omission, before estimating SE.
print(distinct(splits,panel,model,comparison,select,status) %>% filter(status=="weak"))
pair_outcomes <- function(full,part) {
  outcomes <- sort(unique(full$outcome))
  names_by_row <- function(x) setNames(x$difference,x$outcome)[outcomes]
  B2 <- names_by_row(full[full$select==1L, ])
  B1 <- names_by_row(full[full$select==2L, ])
  stopifnot(nrow(full)==2*length(outcomes),nrow(part)==38L,all(full$select+full$evaluate==3))
  selected <- part[part$select==1, ]
  exchanged <- part[part$select==2, ]
  first <- as.matrix(selected[match(chromosomes,selected$omitted),outcomes])
  second <- as.matrix(exchanged[match(chromosomes,exchanged$omitted),outcomes])
  stopifnot(all(is.finite(first)),all(is.finite(second)),!anyNA(B1),!anyNA(B2))
  flagged <- if (full$model[1]=="unweighted") 0L else sum(part$balance!="balanced")
  list(B2=B2,B1=B1,estimate=(B2+B1)/2,omitted=(first+second)/2,flagged=flagged)
}
example <- pair_outcomes(filter(splits,panel=="ub",comparison=="active",model=="unweighted"),
                         filter(refits,panel=="ub",comparison=="active",model=="unweighted"))
print(sapply(example[c("B2","B1","estimate")],function(x) x["core_adult_total_d"]))

# 2. Compute the active-minus-inactive contrast within each half and
# omission. This preserves chromosome covariance between the two estimates.
combine_groups <- function(full,part) {
  rows <- list()
  for (label in unique(full$panel)) for (method in unique(full$model)) {
    base <- full[full$panel==label & full$model==method, ]
    leave_out <- part[part$panel==label & part$model==method, ]
    estimates <- list()
    for (question in unique(base$comparison)) {
      a <- base[base$comparison==question, ]
      if (!all(a$status %in% c("balanced","unweighted"))) next
      estimates[[question]] <- pair_outcomes(a,leave_out[leave_out$comparison==question, ])
    }
    stopifnot(all(c("active","inactive","all_ring") %in% names(estimates)))
    interaction <- Map("-",estimates$active,estimates$inactive)
    interaction$flagged <- estimates$active$flagged+estimates$inactive$flagged
    estimates$extra_in_active <- interaction
    for (question in names(estimates)) {
      x <- estimates[[question]]
      residual <- sweep(x$omitted,2,colMeans(x$omitted))
      width <- qt(.975,18)*sqrt((18/19)*colSums(residual^2))
      rows[[length(rows)+1L]] <- data.frame(panel=label,model=method,comparison=question,
        outcome=names(x$estimate),B2=x$B2,B1=x$B1,estimate=x$estimate,lo=x$estimate-width,
        hi=x$estimate+width,n_subfits_flagged=x$flagged,row.names=NULL)
    }
  }
  bind_rows(rows)
}
paired <- combine_groups(splits,refits)
print(paired %>% filter(panel=="ub",outcome=="core_adult_total_d",comparison=="all_ring"))
write_precise(paired,file.path(tables,"paired_weights.tsv.gz"))

# 3. The original exchange was a ten-significant-digit TSV. Keep this
# second computation for direct comparison, and report full precision above.
release <- function(x) {
  for (field in names(x)[vapply(x,is.double,TRUE)]) x[[field]] <- as.numeric(sprintf("%.10g",x[[field]]))
  x
}
published <- combine_groups(release(splits),release(refits))
write_precise(published,file.path(tables,"paired_weights_10digits.tsv.gz"))
check <- direct %>% filter(spec=="main",metric=="mean",region=="core",group=="difference") %>%
  transmute(panel,outcome=paste0("core_adult_",mark,"_d"),direct=adult) %>%
  inner_join(filter(paired,model=="unweighted",comparison=="extra_in_active"),
             by=c("panel","outcome"),relationship="one-to-one")
print(check[c("panel","outcome","direct","estimate")])
stopifnot(nrow(check)==6L,max(abs(check$direct-check$estimate))<1e-6)
cat("Paired estimates at both precisions in",tables,"\n")
