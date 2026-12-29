# 34_regional/section_34s1_within_gene.R
# Do two parts of the same gene show different DNA and chromatin responses?
# Unit  a full 25 kb bin inside one coding locus. Every gene has unit weight.
# Inputs  34f regional profiles, 34p1 masked measurements, 34q2 gene assignments
# Outputs  34_regional/tables/within_gene{.tsv,_values.tsv.gz,_membership.rds,
#          _residuals.rds,_terms.rds,_Kirrel3.tsv,_ranks.tsv}
# Working directory  research/R. Rscript 34_regional/section_34s1_within_gene.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_inputs.R")
source("34_regional/within_gene.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
genes <- fread("03_regions/tables/genes.tsv.gz")
example <- "Kirrel3"
id <- genes[name == example,ensembl]
stopifnot(length(id) == 1L)
raw <- d[!is.na(single)]
cat(nrow(raw),"bins contained in",uniqueN(raw$single),"genes before the three-bin condition\n")

# 34s1.1  Inspect Kirrel3 before adjusting for other measurements ----------
# In 34q a bin touching two coding bodies was excluded. Of the remaining
# bins, each must lie within the same gene from start to end. Here the
# example has multiple positions and each contributes equally to its mean.
example_bins <- raw[single == id, .(chrom,start,end,single,position,ncg,cov_count,adult_change,
    adult_ub_response,adult_total_response,adult_fraction_response)]
example_bins[, share_from_mean := adult_fraction_response - mean(adult_fraction_response)]
example_bins[, pc_from_mean := adult_change - mean(adult_change)]
example_bins[, gene_weight := 1/.N]
print(example_bins[, .(start,position,ncg,cov_count,share_from_mean,pc_from_mean)])
write_precise(example_bins,file.path(out,"within_gene_Kirrel3.tsv"))

# 34s1.2  Retain three bins after each sensitivity restriction ------------
# Exclude a zero denominator for the share before testing gene size.
# An off-peak comparison needs ten remaining common sites. The middle
# comparison uses the central 70% of the coding body by bin midpoint.
populations <- list(all = rep(TRUE,nrow(raw)),outside_ATAC = raw$full_n >= 10L,
                    high_RNA = raw$cov_count >= 500L, middle = raw$position >= .15 & raw$position <= .85)
raw[, position2 := position^2]
raw[, position3 := position^3]
raw[, left := as.integer(position < .2)]
raw[, right := as.integer(position > .8)]
position_terms <- c("position","position2","position3","left","right")
local <- setdiff(grep("^(cov_|near_100_|near_500_)", names(raw),value = TRUE),"cov_count")
models <- list(within = character(),position = position_terms,local_RNA = c(position_terms,local),
               RNA_chromatin = c(position_terms,local,setdiff(structural,ub_change)))
predictors <- c(pc_change,ub_change)
endpoints <- paste0("bin_",names(age_targets))
np <- reticulate::import("numpy",convert = FALSE)
rng <- np$random$default_rng(5270L)
draws <- array_from_file(rng$multinomial(19L,np$array(rep(1/19,19L)),size = 5000L))
saveRDS(list(models = models,predictors = predictors,outcomes = endpoints,draws = draws),
        file.path(out,"within_gene_terms.rds"))

# 34s1.3  Subtract gene means and adjust using other chromosomes ----------
# Each model predicts both the DNA and the chromatin response. Use
# only the same test positions for their residual correlation. Repeating
# the analysis with three alternate filters tests different explanations.
membership <- residuals <- ranks <- summaries <- gene_estimates <- list()
for (cohort in names(populations)) {
    fields <- if (cohort == "outside_ATAC") paste0("full_",names(age_targets)) else unname(age_targets)
    valid <- is.finite(raw[[fields[2L]]])
    candidates <- raw[, .(chrom,start,end,single,position,coverage = populations[[cohort]],defined = valid)]
    candidates[, measured := sum(coverage & defined),by = single]
    candidates[, eligible := coverage & defined & measured >= 3L]
    membership[[cohort]] <- candidates
    x <- raw[candidates$eligible]
    x[, (endpoints) := .SD, .SDcols = fields]
    genes_here <- sort(unique(x$single),method = "radix")
    index <- match(x$single,genes_here)
    n <- tabulate(index,length(genes_here))
    weight <- 1/n[index]
    chrom <- as.integer(sub("^chr","",x$chrom))
    stopifnot(all(n >= 3L), max(x[,uniqueN(chrom),by = single]$V1) == 1L,
              all(abs(rowsum(weight,index) - 1) < 1e-12))
    cat(cohort,nrow(x),"bins,",length(n),"genes,",sum(n >= 5L),"with five or more bins\n")
    y <- gene_center(as.matrix(x[,c(predictors,endpoints),with = FALSE]),index,n)
    for (adjustment in names(models)) {
        terms <- models[[adjustment]]
        if (length(terms)) {
            design <- gene_center(as.matrix(x[, ..terms]),index,n)
            fit <- gene_prediction(design,y,chrom,weight)
            residual <- fit$residual
            ranks[[paste(cohort,adjustment)]] <- cbind(cohort = cohort,control = adjustment,fit$rank)
        } else residual <- y
        residuals[[paste(cohort,adjustment)]] <- residual
        for (predictor in predictors) for (endpoint in endpoints) {
            z <- gene_association(residual[,predictor],residual[,endpoint],index,n,chrom,weight,draws)
            label <- paste(cohort,adjustment,predictor,endpoint)
            summaries[[label]] <- cbind(cohort = cohort,control = adjustment,predictor = predictor,
                                        outcome = endpoint,z$estimate)
            focal <- (predictor == pc_change & endpoint == "bin_fraction") |
                     (predictor == ub_change & endpoint == "bin_total")
            if (adjustment == "RNA_chromatin" && focal) {
                gene_estimates[[label]] <- data.table(cohort,predictor,outcome = endpoint,gene = genes_here,
                                                       n,covariance = z$covariance)
            }
        }
    }
}
summary <- rbindlist(summaries)
print(summary[cohort == "all" & control %in% c("within","RNA_chromatin") &
              outcome %in% c("bin_total","bin_fraction")])
write_precise(summary,file.path(out,"within_gene.tsv"))
write_precise(rbindlist(gene_estimates),file.path(out,"within_gene_values.tsv.gz"))
fwrite(rbindlist(ranks),file.path(out,"within_gene_ranks.tsv"),sep = "\t")
saveRDS(membership,file.path(out,"within_gene_membership.rds"))
saveRDS(residuals,file.path(out,"within_gene_residuals.rds"))
cat("Saved eligible positions, weighted residuals and estimates in",out,"\n")
