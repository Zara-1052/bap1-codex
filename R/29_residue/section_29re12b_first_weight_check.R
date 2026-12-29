# 29_residue/section_29re12b_first_weight_check.R
# Why did the first verification stop before fitting the gene effects?
# Unit    a comparison gene under direct or overlap weighting, retaining the original erroneous expression
# Inputs  29re08 sites, 29re09 weights and 29re07 reserved RNA observations
# Outputs 29_residue/historical/ first_comparison_mass.tsv and first_weight_error.tsv.gz
# From research/R in mariner_env run
# Rscript 29_residue/section_29re12b_first_weight_check.R

# Historical verification only. Use 29re12 for the revised calculation.
library(data.table)
setDTthreads(1L)
source("29_residue/independent_models.R")
dest <- "29_residue/historical"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
d <- selected_gene("initial")
rna <- readRDS(file.path(residue_root,"rna_observations.rds"))
weights <- fread(file.path(residue_root,"residue_genes_initial_weights.tsv.gz"))[
        selection=="confirmed" & reference=="others"]
held <- rna_reserved(rna$meta) & rna$meta$stage=="adult"

# 29re12b.1  Evaluate the former R expression with the original precedence ----
# An unparenthesized ! includes the following division in its
# operand. It leaves a unit weight on each direct comparison
# gene, losing the intended normalization by the number of genes.
summary <- rows <- list()
for (scope in c("all","located")) {
  use <- if (scope=="all") rep(TRUE,nrow(d)) else d$at_701
  group <- d[use]
  nominate <- group$confirmed=="higher"
  balanced <- gene_propensity(group,nominate)
  for (rule in c("direct","matched")) {
    wt <- if (rule=="direct") rep(1,nrow(group)) else balanced
    former <- wt*!nominate/sum(wt[!nominate])
    revised <- wt*(!nominate)/sum(wt[!nominate])
    prior <- weights[population==scope & method==rule]
    stopifnot(identical(prior$id,group$id10),all(former==wt*(!(nominate/sum(wt[!nominate])))),
        abs(sum(revised)-1)<1e-10,max(abs(revised-prior$comparison))<1e-7)
    key <- data.table(population=scope,method=rule)
    rows[[length(rows)+1L]] <- cbind(key,group[,.(landmark,id10)],former=former,revised=revised)

    # 29re12b.2  Quantify the potential scale error separately ----
    # The first test stopped on the direct arm. These hypothetical
    # unchecked mean differences never entered the published table.
    signal <- rna$raw[use,held]
    old <- crossprod(former,signal)
    correct <- crossprod(revised,signal)
    summary[[length(summary)+1L]] <- cbind(key,original_mass=sum(former),corrected_mass=sum(revised),
           largest_error=max(abs(former-prior$comparison)),corrected_error=max(abs(revised-prior$comparison)),
           would_change_log_level=max(abs(old-correct)),first_attempt=scope=="all" & rule=="direct")
  }
}
audit <- rbindlist(summary)
print(audit)
write_precise(audit,file.path(dest,"first_comparison_mass.tsv"))
write_precise(rbindlist(rows),file.path(dest,"first_weight_error.tsv.gz"))
cat("Saved the verification error and separate normalization fix in",dest,"\n")
