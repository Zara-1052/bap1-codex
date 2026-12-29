# 56_mixtures/mature_classes.R
# The pilot question concerns strand differences. A second question
# concerns the amount of modified CG, where one measured side is enough.
# Keep the original twelve cell classes and higher-coverage seven in order.
source("56_direction/nuclear_pairs.R")
source("56_pilot/pair_estimates.R")
mixture_folder <- "56_mixtures/tables"
reference_seven <- c("Granule","Golgi","MLI","MLI_Cdh22","Purkinje","Oligo","Bergmann")
reference_twelve <- function() {
  classes <- read.delim(file.path(direction_tables,"atlas_classes.tsv"))
  labels <- sort(unique(classes$category),method="radix")
  stopifnot(all(table(classes$category,classes$half)==1L),length(labels)==12L,
            all(reference_seven %in% labels),sum(classes$n_cells)==391L)
  labels
}
profile_keys <- c("population","category","group","support")
profile_terms <- c("mean_T","strand_intercept","A","B","TM","D1","shift_A","shift_TM")
adult_levels <- c("ctrl_F","ctrl_M","mut_F","mut_M")
pair_roles <- function(screen,roster) {
  age_roles(as.integer(substr(screen,1,1)),as.integer(substr(screen,2,2)),roster)
}
class_calls <- function(name,half) {
  if (half %in% c("both","all")) read_half(name,0)+read_half(name,1) else read_half(name,half)
}
# Pool integer observations in a reference class before division.
# Both strands must occur at the position, possibly in different nuclei.
class_strands <- function(name,half) {
  reads <- class_calls(name,half)
  n <- reads[,,2]
  t <- 100*reads[,,1]/n
  stopifnot(all(is.finite(t)==(n>0)))
  list(covered=rowSums(n>0)==2L,gap=t[,1]-t[,2],level=rowMeans(t))
}
reference_panels <- function(names,half) {
  groups <- list(list(support="external",category="all",labels=character()))
  for (name in names) {
    groups[[length(groups)+1L]] <- list(support="per_class",category=name,labels=name)
    if (name!="Granule")
      groups[[length(groups)+1L]] <- list(support="paired",category=name,labels=c(name,"Granule"))
  }
  if (half=="both")
    groups[[length(groups)+1L]] <- list(support="common",category="seven",labels=reference_seven)
  groups
}
# Mean total and strand coefficients share positions, but only the
# age and class observations have separate measured strands. Return
# the sizes after omission for inspection in addition to the full n.
reference_fits <- function(x,gap,total,chrom) {
  n <- tabulate(chrom,19L)
  if (sum(n)-max(n)<80L) return(NULL)
  block <- chromosome_products(x,gap,chrom)
  full <- Reduce("+",block)
  grams <- c(list(full),lapply(block,function(b) full-b))
  if (any(vapply(grams,function(g) kappa(g[,1:7],exact=TRUE),0.)>1e4)) return(NULL)
  beta <- vapply(grams,solve_moments,matrix(0,7,ncol(gap)),predictors=colnames(x),outcomes=colnames(gap))
  stopifnot(max(abs(beta[,,1]-lm.fit(x,gap)$coefficients))<1e-7)
  sums <- matrix(0,19L,ncol(total),dimnames=list(autosomes,colnames(total)))
  a <- rowsum(total,chrom,reorder=FALSE)
  sums[as.integer(rownames(a)),] <- a
  counts <- c(sum(n),sum(n)-n)
  means <- jack_totals(sums)/counts
  records <- lapply(seq_len(ncol(total)),function(j) {
    out <- data.frame(outcome=colnames(total)[j],omit=0:19,mean_T=means[,j],row.names=NULL)
    if (j<=ncol(gap)) {
      slopes <- t(beta[,j,])
      colnames(slopes) <- profile_terms[-1]
      out <- data.frame(out,slopes)
    }
    out
  })
  list(profile=dplyr::bind_rows(records),counts=counts)
}
