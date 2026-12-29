# 34_regional/section_34j2_recalibrated_effects.R
# What changes when the 99th percentile is recomputed after relabeling the early tracks?
# Unit  an early H2A.Z library in a contrast or one clean 25 kb bin
# Inputs  34e masks, 34i assignments and 34j1 remapped 50 bp heights
# Outputs  34_regional/identity/rescaled/{models.tsv,changes.tsv,libraries.tsv,
#          ranks.rds,changed_bins.tsv,correlations.tsv}
# Working directory  research/R. Rscript 34_regional/section_34j2_recalibrated_effects.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/identity_effects.R")
source("34_regional/regional_assays.R")
setDTthreads(1L)
folder <- "34_regional/identity"
out <- file.path(folder,"rescaled")
dir.create(out,showWarnings = FALSE)
all <- readRDS("34_regional/tables/multi25.rds")
masks <- readRDS("34_regional/tables/multi25_membership.rds")
fixed <- fread(file.path(folder,"models.tsv"))
assigned <- fread(file.path(folder,"libraries.tsv.gz"))
measurements <- readRDS(file.path(folder,"repeated_heights.rds"))
base <- all[clean == TRUE]
for (key in c("chrom","start","end")) stopifnot(identical(base[[key]],masks$coordinates[[key]]))
marks <- c("zac","zub")
labels <- unique(assigned[stage == "early" & mark %in% marks,.(version,stage,mark,track,condition,batch,sex)])
versions <- c("recorded","exchange","exclude")

# 34j2.1  Every changed height is already averaged through the 1 kb tile
# handoff. Preserve all controls, including those with a new scale.
fits <- libraries <- correlations <- list()
ranks <- copy(masks$coordinates)
for (id in versions) {
    for (label in marks) {
        group <- labels[version == id & mark == label]
        data <- base[,group$track,with = FALSE]
        for (name in intersect(group$track,names(measurements))) {
            scores <- measurements[[name]]$regional
            if (id %in% colnames(scores)) data[, (name) := scores[all$clean,id]]
        }
        intensity <- column_ranks(as.matrix(data))
        change <- replicate_means(intensity[,group[condition == "mut",track],drop = FALSE]) -
                  replicate_means(intensity[,group[condition == "ctrl",track],drop = FALSE])
        ranks[, (paste(id,label,sep = "_")) := change]
        subset <- base$both & base$flip
        correlations[[paste(id,label)]] <- rbindlist(lapply(c("P13_change","adult_change","did"),function(k)
              data.table(version = id,mark = label,score = k,n = sum(subset),
                         rho = cor(change[subset],base[[k]][subset],method = "spearman"))))
        # Refit the affected assays under both PC1 boundary definitions.
        for (boundary in c("historical","exact")) {
            assignments <- masks[[boundary]]
            for (name in names(assignments)) {
                high <- assignments[[name]] == 1L
                low <- assignments[[name]] == -1L
                result <- regional_test(data,group,high,low,name)
                sensitivity <- identity_contrast(result$libraries$difference,group$condition == "mut",group$batch)
                result$summary[, `:=`(welch_low = sensitivity$lo,welch_high = sensitivity$hi,
                           welch_p = sensitivity$p,n_perm = sensitivity$n_perm,p_perm = sensitivity$p_perm)]
                tag <- data.table(version = id,boundary)
                key <- paste(id,label,boundary,name)
                fits[[key]] <- cbind(tag,result$summary)
                libraries[[key]] <- cbind(tag,result$libraries)
            }
        }
    }
}

# 34j2.2  Recalculate each complete BH family, including unaffected assays
# The assignment-only estimates remain the reference for isolating the
# additional consequence of repeated percentile scaling.
unaffected <- fixed[!(stage == "early" & mark %in% marks)]
models <- rbind(unaffected,rbindlist(fits),use.names = TRUE,fill = TRUE)
models[,q_within_comparison := p.adjust(p,"BH"),by = .(version,boundary,subset)]
models[,q_across_all := p.adjust(p,"BH"),by = .(version,boundary)]
keys <- c("version","boundary","subset","stage","mark")
prior <- fixed[,.(version,boundary,subset,stage,mark,fixed = contrast,ref_lo = lo,ref_hi = hi,
                  ref_q = q_across_all,ref_within = q_within_comparison,ref_perm = p_perm)]
impact <- merge(prior,models,by = keys)
impact[, `:=`(scale_shift = contrast - fixed,sign_change = sign(contrast) != sign(fixed),
       interval_change = (lo > 0) != (ref_lo > 0) | (hi < 0) != (ref_hi < 0),
       overall_change = (q_across_all < .05) != (ref_q < .05),
       within_change = (q_within_comparison < .05) != (ref_within < .05),
       permutation_change = (p_perm < .05) != (ref_perm < .05))]
print(impact[stage == "early" & mark %in% marks & subset == "higher" & boundary == "historical",
        .(version,mark,fixed,contrast,scale_shift,lo,hi,q_across_all,p_perm)])
print(impact[,.(intervals = sum(interval_change),overall = sum(overall_change),within = sum(within_change)),
             by = .(version,boundary)])
write_precise(models,file.path(out,"models.tsv"))
write_precise(impact,file.path(out,"changes.tsv"))
write_precise(rbindlist(libraries),file.path(out,"libraries.tsv"))
write_precise(rbindlist(correlations),file.path(out,"correlations.tsv"))
saveRDS(ranks,file.path(out,"ranks.rds"))
previous <- readRDS(file.path(folder,"ranks.rds"))
changes <- rbindlist(lapply(setdiff(names(ranks),c("chrom","start","end")),function(name) {
    z <- ranks[[name]] - previous[[name]]
    data.table(assay = name,n = length(z),changed = sum(z != 0),max_abs = max(abs(z)),
            direction_switches = sum(sign(ranks[[name]]) != sign(previous[[name]])))
}))
print(changes)
write_precise(changes,file.path(out,"changed_bins.tsv"))
cat("Saved recalibrated regional comparisons under",out,"\n")
