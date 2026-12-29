# 88_maturation/reference_ranges.R
source("88_maturation/maturation_sites.R")
lab_names <- c("P12_C","P12_M","adult_C","adult_M")
tests <- c(names(bands),"core_mid","core_outer")
panels <- list(raw_U=c("KR","Ac"),original=c("KR","Ac"),ring=c("R_gain","R_below"))
class_names <- function(tag) {
  if (tag=="lab") return(character())
  n <- as.integer(sub("^c([0-9]+).*","\\1",tag))
  mature_cells[seq_len(n)]
}
# An assignment chooses one control and one mutant pool per age.
# CAC has two group tracks shared by all eight assignments.
profile_labels <- function(ids,assignment,code) {
  if (code=="cac") return(c(adult_C="ctrl",adult_M="mut"))
  stopifnot(sum(ids$assignment==assignment)==1)
  setNames(as.character(ids[ids$assignment==assignment,lab_names]),lab_names)
}
reference_sets <- function(code,tag) {
  classes <- class_names(tag)
  if (code=="cac") return(if (tag=="lab") list() else list(adult=classes))
  groups <- list(laboratory=c("P12_C","adult_C"))
  if (tag=="lab") return(groups)
  groups$ages <- c("P7","P21","Granule")
  groups$ages_lab <- c(groups$ages,groups$laboratory)
  if (length(classes)>=7) {
    groups$adult <- classes
    groups$combined <- c(classes,"P7","P21",groups$laboratory)
    groups$external <- c(classes,"P7","P21")
    if (length(classes)==12) groups$combined7 <- c(classes[1:7],"P7","P21",groups$laboratory)
  }
  if (endsWith(tag,"_halves"))
    groups$split_granule <- c(classes[-1],"g0","g1","P7","P21",groups$laboratory)
  groups
}

# Return a mass and one weighted numerator per measurement for
# each autosome. A chromosome with no windows has zero mass.
chromosome_sums <- function(values,weight,chrom) {
  stopifnot(length(weight)==nrow(values),all(is.finite(values)),all(weight>0),all(chrom %in% 1:19))
  terms <- cbind(weight=weight,values*weight)
  totals <- matrix(0,19,ncol(terms),dimnames=list(NULL,colnames(terms)))
  g <- rowsum(terms,chrom,reorder=TRUE)
  totals[as.integer(rownames(g)),] <- g
  totals
}
resampled_means <- function(sums,draws) {
  totals <- draws%*%sums
  if (any(totals[,1]<=0)) stop("Missing group in draw ",which(totals[,1]<=0)[1]-1L)
  totals[,-1,drop=FALSE]/totals[,1]
}
bootstrap_summary <- function(x) {
  stopifnot(all(is.finite(x)))
  ci <- quantile(x[-1],c(.025,.975),names=FALSE,type=7)
  data.frame(mean=unname(x[1]),lo=ci[1],hi=ci[2])
}
read_sums <- function(code) {
  path <- file.path(mature_tables,paste0(code,"_sums_11g.tsv.gz"))
  read.delim(path,check.names=FALSE)
}
