# 34_regional/section_34s5_trans_and_rna.R
# Do contacts with other chromosomes add information after RNA adjustment?
# Unit  a 100 kb parent with three or four eligible 25 kb observations
# Inputs  34l3 trans profiles, 34r1 design, RNA, chromatin and masked DNA
# Outputs  34_regional/tables/trans_RNA_{models,improvement,errors,perms,residual}.tsv
#          and trans_RNA_support.rds
# Working directory  research/R. Rscript 34_regional/section_34s5_trans_and_rna.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_inputs.R")
source("34_regional/label_contrasts.R")
source("34_regional/block_means.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
trans <- readRDS(file.path(out,"trans_axis_profile.rds"))
rna <- readRDS(file.path(out,"rna_adjust_design.rds"))$models$RNA_all
keys <- c("chrom","b100")
current <- unique(c(history_fields,pc_change))
targets <- age_targets[c("fraction","total")]
masked <- setNames(c("full_fraction","full_total"),names(targets))

# 34s5.1  Link the two resolutions without imputing missing children ------
# Use all measured 25 kb children for local predictors. The masked DNA
# mean uses just children with ten sites after ATAC removal. Require
# at least three such children to enter the masked comparison.
fields <- c(current,rna,unname(targets))
groups <- regional_blocks(d,fields,4L)
parent <- cbind(groups$key, n = groups$n, as.data.table(groups$mean))
setnames(parent,"block","b100")
for (field in unname(masked)) {
    keep <- d$full_n >= 10L & is.finite(d[[field]])
    within <- groups$index[keep]
    sorted <- order(within,method = "radix")
    counts <- tabulate(within,nrow(parent))
    value <- matrix(d[[field]][keep][sorted],ncol = 1L)
    totals <- as.numeric(group_totals(within[sorted],value,nrow(parent)))
    parent[, (field) := ifelse(counts > 0L,totals / counts,NA_real_)]
    if (field == "full_fraction") parent[, n_mask := counts]
}
support <- parent[, ..keys]
support[, c("children","masked_children","map") :=
    .(parent$n,parent$n_mask,!is.na(trans[parent,on = keys,which = TRUE]))]
print(support[, .N,by = .(sufficient = children >= 3L, map, sufficient_masked = masked_children >= 3L)])
stopifnot(!anyDuplicated(parent,by = keys),!anyDuplicated(trans,by = keys))
paired <- parent[trans,on = keys,which = TRUE]
stopifnot(!anyNA(paired), all(parent$n[paired] >= 3L), all(parent$n[paired] == trans$n))
x <- parent[paired]
for (field in intersect(fields,names(trans))) stopifnot(all(x[[field]] == trans[[field]]))
additional <- setdiff(names(trans),names(x))
x <- cbind(x,trans[, ..additional])
saveRDS(list(keys = d[, ..bed_keys], index = groups$index, support = support,
             selected = paired, local = parent[paired]),file.path(out,"trans_RNA_support.rds"))

# 34s5.2  Compare the two ages of PC1 and trans preference --------------
# All models include pooled trans levels, chromatin and early DNA.
# Compare the joint model with one lacking both PC1 shifts, both trans
# shifts, or just one stage of one signal.
base <- c(setdiff(current,c(early_pc,pc_change)),"P13_mean","adult_mean")
pc <- c(early_pc,pc_change)
early <- "P13_shift"
adult <- "adult_shift"
models <- list(both_PC = c(base,pc), before_RNA = c(base,pc,early,adult), base = c(base,rna),
    PC = c(base,rna,pc),trans = c(base,rna,early,adult),joint = c(base,rna,pc,early,adult),
    no_E_PC = c(base,rna,pc_change,early,adult),no_A_PC = c(base,rna,early_pc,early,adult),
    no_E_trans = c(base,rna,pc,adult),no_A_trans = c(base,rna,pc,early))
tests <- model_pairs(
    c("both_PC","base","base","PC","trans","before_RNA","no_E_PC","no_A_PC","no_E_trans","no_A_trans"),
    c("before_RNA","PC","trans",rep("joint",7L)))
scores <- gains <- errors <- assignments <- residuals <- list()
labels <- genotype_contrasts(3L)
for (metric in trans_metrics) {
    for (stage in contact_ages) {
        tracks <- paste(stage,hic_libraries,metric,sep = "_")
        y <- as.matrix(x[, ..tracks])
        x[, (paste0(stage,"_mean")) := replicate_means(y)]
        x[, (paste0(stage,"_shift")) := replicate_means(y[,4:6]) - replicate_means(y[,1:3])]
    }
    for (cohort in c("all","masked")) {
        rows <- if (cohort == "all") rep(TRUE,nrow(x)) else x$n_mask >= 3L
        outcomes <- if (cohort == "all") targets else masked
        fit <- regional_accuracy(x[rows],outcomes,models,tests,numerical_order = "release")
        key <- paste(metric,cohort)
        scores[[key]] <- cbind(metric = metric,cohort = cohort,fit$metrics)
        gains[[key]] <- cbind(metric = metric,cohort = cohort,fit$changes)
        errors[[key]] <- cbind(metric = metric,cohort = cohort,fit$errors)
    }

    # 34s5.3  Relabel entire residual library profiles ---------------------
    # First forecast all six individual maps per age and the two DNA
    # outcomes. Then compute all 20 possible differences using their
    # held-out residuals. Count both signs in each absolute test.
    tracks <- paste(rep(contact_ages,each = 6L),hic_libraries,metric,sep = "_")
    y <- as.matrix(x[, c(unname(targets),tracks),with = FALSE])
    projections <- chromosome_predictions(x,models[c("PC","both_PC")],y,numerical_order = "release")
    for (model in names(projections)) {
        remaining <- y - projections[[model]]
        for (stage in contact_ages) {
            fields <- paste(stage,hic_libraries,metric,sep = "_")
            changes <- signed_changes(remaining[,fields],labels)
            for (outcome in unname(targets)) {
                rho <- as.numeric(cor(remaining[,outcome],changes,method = "spearman"))
                key <- paste(metric,model,stage,outcome)
                assignments[[key]] <- data.table(metric,model,stage,outcome,control_indices = colnames(labels),rho)
                residuals[[key]] <- data.table(metric,model,stage,outcome,n = nrow(x),resid_rho = rho[1],
                     n_ge = sum(abs(rho) >= abs(rho[1]) - 1e-8),n_perms = length(rho),
                     smallest = min(rho),largest = max(rho))
            }
        }
    }
    cat(metric,"complete\n")
}
changes <- rbindlist(gains)
print(changes[cohort == "all" & outcome == "fraction" & model1 == "PC" & model2 == "joint",
              .(metric,delta_q2,p025,p975,chrom_better)])
write_precise(rbindlist(scores),file.path(out,"trans_RNA_models.tsv"))
write_precise(changes,file.path(out,"trans_RNA_improvement.tsv"))
write_precise(rbindlist(errors),file.path(out,"trans_RNA_errors.tsv"))
write_precise(rbindlist(assignments),file.path(out,"trans_RNA_perms.tsv"))
write_precise(rbindlist(residuals),file.path(out,"trans_RNA_residual.tsv"))
cat("Saved trans predictions, held-out errors and all map assignments in",out,"\n")
