# 29_methyl/k36_adjustment.R
# Additional H3K36me3 constraints enter *after* the two
# response groups have been chosen independently of this assay.
source("29_methyl/four_arms.R")
k36_tests <- list(library=c("control","both","control_all","both_all"),
      public=c("public_subset","public_tri"),component=c("subtract_A","subtract_B"))
tri_inputs <- function(population) {
  panel <- four_panel(population)
  measured <- readRDS("29_polycomb/tables/rebalance/arrays.rds")
  variants <- readRDS("29_residue/tables/subtracted_profiles.rds")
  ranks <- readRDS("29_specificity/tables/normal_ranks.rds")
  i <- match(panel$d$landmark,measured$landmark)
  j <- match(panel$d$landmark,ranks$landmark)
  stopifnot(!anyNA(i),!anyDuplicated(i),!anyDuplicated(ranks$landmark),
      identical(variants$landmark,measured$landmark),identical(panel$d$chrom,measured$chrom[i]),
      all(panel$d$center==measured$center[i]),all(panel$d$chrom[!is.na(j)]==ranks$chrom[j[!is.na(j)]]))
  tri <- measured$k36me3[i,,,drop=FALSE]
  public <- ranks$H3K36me3_adj_P21[j]
  adjusted <- lapply(variants$adjusted,function(y)y[i,,,drop=FALSE])
  stopifnot(identical(dim(tri),dim(panel$k)),mean(is.finite(public))>.8)
  list(panel=panel,tri=tri,public=public,adjusted=adjusted)
}
# Measure baseline and response under the reserved K36
# assignment, in the verification animals and in all six.
tri_readouts <- function(model,plan,public=FALSE) {
  base <- pair_ids(plan$baseline_k_ids)
  reserved <- pair_ids(plan$verify_k)
  selected <- pair_ids(plan$choose_k)
  stopifnot(identical(sort(c(base,reserved,selected)),1:6))
  tri <- model$tri
  change <- tri[,2L,]-tri[,1L,]
  result <- data.table(tri_base=rowMeans(tri[,1L,base]),tri_delta=rowMeans(change[,base]),
            tri_check_control=rowMeans(tri[,1L,reserved]),tri_check_delta=rowMeans(change[,reserved]),
            tri_mean_control=rowMeans(tri[,1L,]),tri_mean_change=rowMeans(change))
  if (public) result[,p21:=model$public]
  result
}
# Public and component scenarios use different denominators.
# 'public_subset' repeats the original model on available sites
# before any P21 rank is balanced.
tri_features <- function(model,choice,kind) {
  x <- copy(choice$data)
  use <- rep(TRUE,nrow(x))
  fields <- character()
  if (startsWith(kind,"public")) {
    use <- is.finite(model$public)
    if (kind=="public_tri") {
      x[,preexisting:=model$public]
      fields <- "preexisting"
    }
  } else {
    component <- kind %in% names(model$adjusted)
    y <- if (component) model$adjusted[[kind]] else model$tri
    cols <- if (component || endsWith(kind,"_all")) 1:6 else pair_ids(choice$keys$baseline_k_ids)
    x[,preexisting:=rowMeans(y[,1L,cols])]
    fields <- "preexisting"
    if (component || startsWith(kind,"both")) {
      x[,delta_tri:=rowMeans(y[,2L,cols]-y[,1L,cols])]
      fields <- c(fields,"delta_tri")
    }
  }
  for (field in fields) x[,(paste0(field,"_sq")):=x[[field]]^2]
  if (length(fields)) fields <- c(fields,paste0(fields,"_sq"))
  list(data=x[which(use)],use=use,terms=c(model$panel$common,fields))
}
tri_weights <- function(population,suite) {
  prefix <- paste0("methyl_tri_",population,"_",suite,"_")
  x <- fread(file.path(methyl_root,paste0(prefix,"weights.tsv.gz")),dec=".")
  if (suite=="component") {
    intact <- tri_weights(population,"library")[kind=="both_all"]
    x <- rbind(x,copy(intact)[,kind:="intact_A"],copy(intact)[,kind:="intact_B"])
  }
  x
}
