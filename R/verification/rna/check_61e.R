# From research/R in mariner_env   Rscript verification/rna/check_61e.R
source("verification/rna/state_tables.R")
source("61_state_mixture/states.R")
# Compare the complete original ordering of within-collection mutant assignments.
it <- reticulate::import("itertools",convert=FALSE)
to_list <- reticulate::import_builtins(convert=FALSE)$list
a <- it$combinations(as.list(c(1L:3L,7L:9L)),3L)
b <- it$combinations(as.list(c(4L:6L,10L:12L)),3L)
combos <- reticulate::py_to_r(to_list(it$product(a,b)))
labels <- t(vapply(combos,function(x) 1:12 %in% unlist(x),logical(12)))
dimnames(labels) <- list(NULL,bulk_names)
expected <- data.frame(assignment=1:400,observed=apply(labels,1,function(z) all(z==mutant)),labels)
checks <- list(check61("genotype_assignments.tsv",expected=expected))
checks$counts <- check61("libraries.tsv.gz")
checks$effects <- check61("effects.tsv.gz",fitted=TRUE)
checks$contrasts <- check61("contrasts.tsv.gz",fitted=TRUE)
write_checks(do.call(rbind,checks),"verification/rna/61e.tsv")
