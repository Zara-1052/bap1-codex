# 35_partners/section_35f_histone_and_ch.R
# Do preferred partners share changes in other histone marks and non-CG DNA?
# Unit  a twofold triple with complete data on both sides and at its center
# Inputs  35e1 triple indices, 34v1 DNA and histone measurements, 34r1 controls
# Outputs  35_partners/tables/partner_chromatin{.tsv,_by_chr.tsv.gz,_support.rds,_draws.rds}
# Working directory  research/R. Rscript 35_partners/section_35f_histone_and_ch.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/partner_covariance.R")
source("34_regional/mark_context.R")
out <- "35_partners/tables"
d <- raw_context()
rna <- readRDS("34_regional/tables/rna_adjust_design.rds")$models$RNA_all
np <- reticulate::import("numpy",convert = FALSE)
rng <- np$random$default_rng(2729L)

# 35f.1  Cross assays for DNA and alternate library halves for histones --
# For a given non-CG context compare the combined EM response with one
# pilot response. They differ in chemistry or depth and can share mice.
# The histone comparison keeps disjoint signal libraries on both sides.
measurements <- list()
for (context in c("CAC","CC","CTC")) for (pilot in c("emseq","wgbs")) {
    fields <- c(paste0("all_",context,"_diff"),paste(pilot,context,sep = "_"))
    measurements[[paste(context,pilot,sep = "_")]] <- as.matrix(d[, ..fields])
}
histones <- c(H2AK119ub = "ub", H3K36me2 = "k36me2", H3K27me3 = "me3")
for (name in names(histones)) {
    fields <- paste0("adult_",histones[[name]],"_half",0:1)
    measurements[[name]] <- as.matrix(d[, ..fields])
}
chromatin <- c(history_fields,pc_change,context_fields)
models <- list(RNA = rna, chromatin = chromatin, combined = c(chromatin,rna))
signals <- list(raw = measurements)
# Fit only on shared support for each context. Preserve missing sites
# at their original coordinates when returning held-out residuals.
for (name in setdiff(names(measurements),names(histones))) {
    y <- measurements[[name]]
    measured <- rowSums(is.finite(y)) == 2L
    predicted <- chromosome_predictions(d[measured],models,y[measured, ],numerical_order = "release")
    for (adjustment in names(predicted)) {
        residual <- matrix(NA_real_,nrow(y),2L)
        residual[measured, ] <- y[measured, ] - predicted[[adjustment]]
        signals[[adjustment]][[name]] <- residual
    }
    cat(name,sum(measured),"measured regions\n")
}
support <- lapply(measurements,function(value) rowSums(is.finite(value)) == 2L)
saveRDS(cbind(d[, ..position_fields],as.data.table(support)),file.path(out,"partner_chromatin_support.rds"))

# 35f.2  Is the result local to the first 500 kb? ------------------------
# Each split has its own measured triples and per-anchor denominator.
# Start from the independent distance search, without choosing neighbors
# on the basis of a DNA or histone measurement.
records <- list()
for (ch in unique(d$chrom)) {
    triples <- readRDS(file.path(out,"independent",paste0(ch,".rds")))
    distances <- list(all = rep(TRUE,nrow(triples)),short = triples$distance <= 20L,long = triples$distance > 20L)
    for (adjustment in names(signals)) for (name in names(signals[[adjustment]])) {
        ok <- support[[name]]
        use <- ok[triples$center] & ok[triples$preferred] & ok[triples$other]
        for (band in names(distances)) {
            subset <- triples[use & distances[[band]]]
            moments <- partner_moments(signals[[adjustment]][[name]],subset)
            records[[paste(ch,band,adjustment,name)]] <- data.table(distance = band,adjust = adjustment,
                                                                    outcome = name,chrom = ch,moments)
        }
    }
    cat(ch,"complete\n")
}
raw <- rbindlist(records)
write_precise(raw,file.path(out,"partner_chromatin_by_chr.tsv.gz"))

# 35f.3  Measure covariance and absolute-error sampling ranges -------------
# Every comparison draws 2,500 chromosome samples from one continuous
# ordered random stream. Keep win and covariance ranges separate.
keys <- c("distance","adjust","outcome")
tests <- unique(raw[, ..keys])
setorderv(tests,keys)
estimates <- draws <- list()
for (i in seq_len(nrow(tests))) {
    key <- tests[i]
    fit <- aggregate_moments(raw[key,on = keys],rng,2500L,np)
    estimates[[i]] <- cbind(key,fit$result)
    draws[[i]] <- fit$draws
}
table <- rbindlist(estimates)
print(table[distance == "all" & adjust == "raw", .(outcome,anchors,win,scaled_gain,gain_low,gain_high)])
write_precise(table,file.path(out,"partner_chromatin.tsv"))
saveRDS(list(settings = tests,draws = draws),file.path(out,"partner_chromatin_draws.rds"))
cat("Saved covariance and error comparisons for all measured pairs in",out,"\n")
