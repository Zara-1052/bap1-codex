# 66_noncg/section_66k5_paired_signal.R
# Do within-tile CAC-versus-CTC pairs show a genotype shift in GST?
# Unit  one DNA-matched segment pair per tile, then one library
# Inputs  66k4 paired segment coordinates and measured signals
# Outputs  66_noncg/tables/{motif_matching_balance,motif_matched_loci,
#          motif_matched_contrasts}.tsv and motif_matched_{pairs.rds,libraries.tsv.gz}
# Working directory  research/R. Rscript 66_noncg/section_66k5_paired_signal.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("66_noncg/segment_motifs.R")
source("66_noncg/library_ratios.R")
setDTthreads(1L)
folder <- "66_noncg/motifs"
out <- "66_noncg/tables"
autosomes <- paste0("chr",1:19)
meta <- fread(file.path(out,"intratile_tracks.tsv"),colClasses = c(batch = "character"))
assay <- meta[,.(track,mark,stage,condition,batch,replicate,role)]
np <- reticulate::import("numpy",convert = FALSE)

# 66k5.1  Map chromosome-specific observation IDs onto a common row order
# The numeric key restarts on each chromosome. A coordinate check protects
# against accidentally using a measurement from a different tile.
matches <- rbindlist(lapply(autosomes,function(ch) readRDS(file.path(folder,paste0(ch,"_pairs.rds")))))
signal <- rbindlist(lapply(autosomes,function(ch) {
    x <- readRDS(file.path(folder,paste0(ch,"_observations.rds")))
    x[, `:=`(chr = ch,local_id = .I-1L)]
    x
}))
stopifnot(!anyDuplicated(signal,by = c("chr","local_id")),!anyDuplicated(matches,by = c("chr","tile_start","subset")))
for (side in c("CAC","CTC")) {
    field <- paste0(side,"_id")
    coordinate <- paste0(side,"_start")
    key <- matches[,.(chr,local_id = get(field))]
    idx <- signal[key,on = c("chr","local_id"),which = TRUE]
    stopifnot(!anyNA(idx),all(signal$start[idx] == matches[[coordinate]]))
    matches[, (paste0(side,"_index")) := idx]
}
print(matches[1:3])
saveRDS(matches,file.path(out,"motif_matched_pairs.rds"))

# 66k5.2  Sum signal across 200 bp segments before taking a ratio
# To assess genomic sensitivity remove one chromosome's contribution
# before dividing. No library-wide pseudocount is needed for these sums.
chromosome_totals <- function(x,chrom) {
    contributions <- rowsum(x,chrom)
    total <- matrix(0,19L,ncol(x),dimnames = list(NULL,colnames(x)))
    total[as.integer(rownames(contributions)),] <- contributions
    estimate <- colSums(total)
    omitted <- -sweep(total,2L,estimate)
    result <- rbind(estimate,omitted)
    stopifnot(all(result > 0))
    result
}
# Per-tile consistency is a different question. Here the pseudocount
# must be applied inside each ratio because either segment can be empty.
locus_shift <- function(x,age) {
    include <- meta$mark == "gst" & meta$stage == age & meta$role == "primary"
    ctrl <- rowMeans(x[,include & meta$condition == "ctrl",drop = FALSE])
    mutant <- rowMeans(x[,include & meta$condition == "mut",drop = FALSE])
    array_from_file(np$log2(np$array((mutant + .25) / (ctrl + .25))))
}

# 66k5.3  Use the same replicate and preparation design as in 66h3
# All assays contribute a primary comparison. Adult GST also has three
# estimates restricted to one preparation, including the single pair.
subgroups <- list()
for (age in unique(meta$stage)) for (name in unique(meta[stage == age,mark])) {
    i <- which(meta$stage == age & meta$mark == name)
    subgroups[[paste(age,name)]] <- list(stage = age,mark = name,batch = "primary",id = i[meta$role[i] == "primary"])
    if (age == "adult" && name == "gst") for (batch_id in unique(meta$batch[i])) {
        subgroups[[batch_id]] <- list(stage = age,mark = name,batch = batch_id,id = i[meta$batch[i] == batch_id])
    }
}
compare_libraries <- function(values,ratios) {
    rbindlist(lapply(subgroups,function(group) {
        x <- values[group$id]
        test <- test_library_ratio(x)
        omitted <- ratios[-1L,group$id,drop = FALSE]
        shift <- rowMeans(omitted[,x$condition == "mut",drop = FALSE]) -
                 rowMeans(omitted[,x$condition == "ctrl",drop = FALSE])
        cbind(data.table(stage = group$stage,mark = group$mark,batch = group$batch),test,
              data.table(jack_se = sqrt(18*mean((shift-mean(shift))^2)),
                         min_drop_chr = min(shift),max_drop_chr = max(shift)))
    }))
}

# 66k5.4  Define groups by the pilot change, independently of GST signal
# The high-minus-low interaction compares two sets within the same
# library. Keep separate levels and response signs for every sensitivity.
balance <- estimates <- detail <- locus <- list()
for (name in unique(matches$subset)) for (selector in tile_selectors) {
    data <- matches[subset == name]
    measures <- list()
    means <- list()
    labels <- data.table(subset = name,selector)
    for (group in c("high","low")) {
        direction <- if (group == "high") 1L else -1L
        d <- data[data[[selector]] == direction]
        chrom <- match(d$chr,autosomes)
        a <- signal[d$CAC_index]
        b <- signal[d$CTC_index]
        stopifnot(all(d$chr == a$chr & d$chr == b$chr),!anyDuplicated(d,by = c("chr","tile_start")))
        key <- paste(name,selector,group)
        support <- cbind(labels[,.(subset,selector)],data.table(group,n = nrow(d),n_chrom = uniqueN(chrom),
               n_CpG = mean(d$CAC_CG),mean_delta_CAC = mean(d$CAC_CAC - d$CTC_CAC),
               mean_delta_GC = mean(d$CAC_GC-d$CTC_GC),max_gap_GC = max(abs(d$CAC_GC-d$CTC_GC)),
               median_separation = median(abs(d$CAC_start - d$CTC_start))))
        for (field in c("n_sites","mc_ctrl","mc_mut","hmc_ctrl","hmc_mut")) {
            support[, (paste0("CAC_",field)) := mean(a[[field]])]
            support[, (paste0("CTC_",field)) := mean(b[[field]])]
        }
        balance[[key]] <- support
        labels[, (paste0("n_",group)) := nrow(d)]
        x <- as.matrix(a[,meta$track,with = FALSE])
        y <- as.matrix(b[,meta$track,with = FALSE])
        measures[[group]] <- log2(chromosome_totals(x,chrom) / chromosome_totals(y,chrom))
        means[[paste0(group,"_mean_CAC")]] <- colMeans(x)
        means[[paste0(group,"_mean_CTC")]] <- colMeans(y)
        for (age in c("adult","P13","P12")) {
            local <- locus_shift(x,age) - locus_shift(y,age)
            locus[[paste(key,age)]] <- data.table(subset = name,selector,group,n = nrow(d),stage = age,
                mean = mean(local),median = median(local),q10 = quantile(local,.1),q90 = quantile(local,.9),
                n_greater = sum(local > 0),n_tied = sum(local == 0),n_less = sum(local < 0))
        }
    }
    measures$difference <- measures$high - measures$low
    for (level in names(measures)) {
        id <- paste(name,selector,level)
        ratio <- measures[[level]]
        values <- cbind(assay,log2ratio = ratio[1,],as.data.table(means))
        tag <- cbind(labels,level)
        detail[[id]] <- cbind(tag,values)
        estimates[[id]] <- cbind(tag,compare_libraries(values,ratio))
    }
}
tests <- rbindlist(estimates)
print(tests[selector == "emseq_CAother" & mark == "gst" & level == "difference" & batch == "primary" & stage == "adult",
            .(subset,n_high,n_low,diff_log2ratio,ci95_low,ci95_high,two_sided_batch_permutation)])
write_precise(tests,file.path(out,"motif_matched_contrasts.tsv"))
write_precise(rbindlist(detail),file.path(out,"motif_matched_libraries.tsv.gz"))
write_precise(rbindlist(balance),file.path(out,"motif_matching_balance.tsv"))
write_precise(rbindlist(locus),file.path(out,"motif_matched_loci.tsv"))
cat("Saved all paired library tests and measurement checks under",out,"\n")
