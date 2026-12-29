# Each key identifies one library or one estimate, including sensitivity axes.
# Use the original table's precision for percentages and standard errors.
# Do not treat denominators, classifications or sample identities as continuous.
source("verification/core/compare.R")
data.table::setDTthreads(2L)
compare_estimates <- function(x, y, label, keys, fields, atol, rtol) {
  if (is.character(x)) x <- read_tsv(x)
  if (is.character(y)) y <- read_tsv(y)
  duplicate <- which(duplicated(x[keys]) | duplicated(y[keys]))
  if (length(duplicate)) {print(x[duplicate[1],keys]); stop("Duplicate in ",label)}
  # Check signs and nominal threshold crossings as discrete outcomes.
  for (field in intersect(names(x),c("delta","lo","hi","low","high","min_pair","max_pair"))) {
    x[[paste0("sign_",field)]] <- sign(x[[field]])
    y[[paste0("sign_",field)]] <- sign(y[[field]])
  }
  for (field in intersect(names(x),c("p","p_perm","q"))) {
    x[[paste0("below_05_",field)]] <- x[[field]] < .05
    y[[paste0("below_05_",field)]] <- y[[field]] < .05
  }
  if (all(c("n_perm","p_perm") %in% names(x))) {
    x$permutations_in_tail <- round(x$n_perm * x$p_perm)
    y$permutations_in_tail <- round(y$n_perm * y$p_perm)
  }
  compare_tables(x, y, label, keys, intersect(fields,names(x)),atol,rtol)
}
effect_fields <- c("delta","se","df","lo","hi","p","wt","mut","min_pair","max_pair","p_perm")
