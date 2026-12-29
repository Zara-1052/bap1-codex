# 35_partners/section_35e3_partner_covariance.R
# Do preferred partners covary more with the center, even after accounting for their spread?
# Unit  an independently selected twofold contact triple from early control maps
# Inputs  35e1 regional row indices, 35e2 batch and adjustment terms
# Outputs  35_partners/tables/partner_covariance{.tsv,_chrom.tsv.gz,_draws.rds}
# Working directory  research/R. Rscript 35_partners/section_35e3_partner_covariance.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/partner_covariance.R")
out <- "35_partners/tables"
inputs <- readRDS(file.path(out,"residuals.rds"))
signals <- inputs$measurements
np <- reticulate::import("numpy",convert = FALSE)
rng <- np$random$default_rng(18750L)

# 35e3.1  Recover weighted moments on one chromosome ---------------------
# This estimate centers each batch separately. An observed difference
# in absolute error alone can arise from a difference in marginal spread.
example <- readRDS(file.path(out,"independent/chr1.rds"))
print(partner_moments(signals$unadjusted$fraction,example))
distances <- c(list(twofold = 4:80),setNames(bands,paste0("twofold_",names(bands))))

# 35e3.2  Compare DNA and nuclear RNA in the same sets of triples ---------
# The same genomic bin can appear at multiple distances. Weights change
# within each subset so every queried center contributes once.
records <- list()
for (ch in unique(inputs$keys$chrom)) {
    triples <- readRDS(file.path(out,"independent",paste0(ch,".rds")))
    stopifnot(all(inputs$keys$chrom[triples$center] == ch))
    for (subset in names(distances)) {
        eligible <- triples[distance %in% distances[[subset]]]
        for (adjustment in names(signals)) for (outcome in names(signals[[adjustment]])) {
            values <- signals[[adjustment]][[outcome]]
            result <- partner_moments(values,eligible)
            records[[paste(ch,subset,adjustment,outcome)]] <- data.table(chrom = ch,subset,adjustment,outcome,result)
        }
    }
    cat(ch,nrow(triples),"twofold comparisons\n")
}
by_chr <- rbindlist(records)
# Retain the historical column names for the chromosome records.
long <- copy(by_chr)
setnames(long,c("var_center","var_preferred","var_other","cov_preferred","cov_other"),
              c("var0","var1","var2","cov1","cov2"))
write_precise(long,file.path(out,"partner_covariance_chrom.tsv.gz"))

# 35e3.3  Pool by anchor count and resample intact chromosomes -----------
# The random stream advances across tests ordered by subset, adjustment
# and outcome. Save every draw with its chromosome label.
keys <- c("subset","adjustment","outcome")
groups <- unique(by_chr[, ..keys])
setorderv(groups,keys)
tests <- weights <- list()
for (i in seq_len(nrow(groups))) {
    group <- groups[i]
    rows <- by_chr[group,on = keys]
    fit <- aggregate_moments(rows,rng,3000L,np)
    tests[[i]] <- cbind(group,fit$result)
    weights[[i]] <- fit$draws
}
results <- rbindlist(tests)
print(results[subset == "twofold" & outcome == "fraction",
         .(adjustment,win,mae_saved,relative_sd,scaled_gain,gain_low,gain_high)])
write_precise(results,file.path(out,"partner_covariance.tsv"))
saveRDS(list(tests = groups,draws = weights),file.path(out,"partner_covariance_draws.rds"))
cat("Saved the scaled covariance comparisons and chromosome calculations in",out,"\n")
