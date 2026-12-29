# 34_regional/section_34t5_donor_overlap.R
# Does the 25 kb association depend on the DNA batch sharing H3K36 donors?
# Unit  one bin on a held chromosome, with pooled and separate batch responses
# Inputs  02c K36 labels, 03b tiles, 34f responses, 34r1 design and 34t2 ranks
# Outputs  34_regional/tables/regional.tsv, regional_chromosomes.tsv.gz,
#          regional_cohort_design.rds
# Working directory  research/R. Rscript 34_regional/section_34t5_donor_overlap.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/joint_marks.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
all_clean <- readRDS(file.path(out,"axis25.rds"))
base <- readRDS(file.path(out,"rna_adjust_design.rds"))$models$base_RNA_P
original <- readRDS(file.path(out,"joint_mark_ranks.rds"))
labels <- fread("02_chromatin_signals/tables/k36_to_pools.tsv")
print(head(labels))
track_names <- paste0("adult_k36me2_",rep(c("ctrl","mut"),each = 6L),"_main_",1:6)

# 34t5.1  Rank all twelve tracks independently from their 1 kb tiles ------
# Unlike 34t2's appended pair, keep the fourth library between 3 and 5
# to reproduce the exact mean order. Average the 25 constituent tile
# means, then rank all 88,448 clean bins before selecting DNA support.
profiles <- matrix(NA_real_,nrow(all_clean),12L,dimnames = list(NULL,track_names))
for (ch in unique(all_clean$chrom)) {
    index <- which(all_clean$chrom == ch)
    first <- all_clean$start[index] %/% 1000L + 1L
    tiles <- read_tiles(ch)
    stopifnot(all(tiles$start[first] == all_clean$start[index]),all(tiles$end[first + 24L] == all_clean$end[index]))
    signals <- as.matrix(tiles[track_names])
    total <- matrix(0,length(index),12L)
    for (j in 0:24) total <- total + signals[first + j, ]
    profiles[index, ] <- total / 25
}
stopifnot(all(is.finite(profiles)))
keep <- all_clean$ncg >= 10L
for (field in bed_keys) stopifnot(all(all_clean[[field]][keep] == d[[field]]))
ranks <- column_ranks(profiles)[keep, ]
previous <- cbind(original$ranks$six$ctrl,original$ranks$six$mut)
stopifnot(all(previous[,track_names] == ranks))
summaries <- list()
pairs <- list(five = c(1L,2L,3L,5L,6L),six = 1:6)
for (version in names(pairs)) {
    index <- pairs[[version]]
    ctrl <- replicate_means(ranks[,index])
    mut <- replicate_means(ranks[,index + 6L])
    summaries[[version]] <- data.table(shift = mut - ctrl, level = (mut + ctrl)/2)
}
stopifnot(max(abs(summaries$five$shift - d[[k36_change]])) < 1e-7,
          max(abs(summaries$five$level - d[[k36_level]])) < 1e-7)

# 34t5.2  Omit one term at a time and test all three DNA definitions -----
# Gaining information in both batches weakens a simple shared-donor
# explanation. It cannot exclude dependence of assay errors on genotype.
targets <- data.table(metric = rep(dna_marks,each = 3L),batch = rep(c("response","batch1","batch2"),4L))
targets[, column := paste("adult",metric,batch,sep = "_")]
y <- as.matrix(d[,targets$column,with = FALSE])
omitted <- c(H2Aub = ub_change, PC1 = pc_change, K36me2 = k36_change,
             H3K27ac = "adult_ac_response",ATAC = "adult_atac_response")
models <- list(full = base,no_RNA = c(structural,pc_change),no_RNA_no_PC = structural)
for (term in names(omitted)) models[[term]] <- setdiff(base,omitted[[term]])
scores <- by_chrom <- design <- list()
for (version in names(pairs)) {
    x <- copy(d)
    if (version == "six") {
        x[, adult_k36me2_response := summaries$six$shift]
        x[, adult_k36me2_meanrank := summaries$six$level]
    }
    for (include in c(TRUE,FALSE)) {
        active <- if (include) models else lapply(models,function(x) x[!grepl("k36me3",x,fixed = TRUE)])
        design[[paste(version,include)]] <- active
        pred <- chromosome_predictions(x,active,y,numerical_order = "release")
        for (term in c(names(omitted),"no_RNA","no_RNA_no_PC")) {
            full <- if (term == "no_RNA_no_PC") "no_RNA" else "full"
            difference <- (pred[[term]] - y)^2 - (pred[[full]] - y)^2
            for (j in seq_len(nrow(targets))) {
                key <- data.table(n_pairs = version,include_me3 = include,
                    metric = targets$metric[j],batch = targets$batch[j],add = term,full)
                values <- y[,j]
                q2 <- prediction_q2(values,pred[[full]][,j])
                gain <- sum(difference[,j]) / sum((values - mean(values))^2)
                stopifnot(abs(gain - q2 + prediction_q2(values,pred[[term]][,j])) < 1e-9)
                # Each chromosome has its own mean in this denominator.
                # It differs from the overall denominator used for paired
                # chromosome resampling in 34r3.
                context <- data.table(chrom = x$chrom,observed = values,saved = difference[,j])
                estimates <- context[, .(n = .N,increment = sum(saved) / sum((observed - mean(observed))^2)),by = chrom]
                correlation <- if (term %in% names(omitted)) cor(x[[omitted[[term]]]],values,method = "spearman") else NA_real_
                id <- paste(version,include,term,j)
                scores[[id]] <- cbind(key,n = nrow(x),q2 = q2,increment = gain,
                               positive = sum(estimates$increment > 0),rho = correlation)
                by_chrom[[id]] <- cbind(key,estimates)
            }
        }
        cat(version,"H3K36me2 pairs, H3K36me3 included",include,"\n")
    }
}
summary <- rbindlist(scores)
print(summary[metric %in% c("total","fraction") & add %in% c("H2Aub","PC1") & batch == "response"])
write_precise(summary,file.path(out,"regional.tsv"))
write_precise(rbindlist(by_chrom),file.path(out,"regional_chromosomes.tsv.gz"))
saveRDS(list(keys = d[, ..bed_keys],ranks = ranks,signals = summaries,terms = design,
             targets = targets,sample_ids = labels),file.path(out,"regional_cohort_design.rds"))
cat("Saved pooled, batch-specific and chromosome gains in",out,"\n")
