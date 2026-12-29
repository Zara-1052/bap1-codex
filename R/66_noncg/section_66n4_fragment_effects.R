# 66_noncg/section_66n4_fragment_effects.R
# Is the within-library GST effect preserved after changing how fragments count?
# Unit  one GST library per length class and window definition
# Inputs  66n1 library counts and 66n3 raw fragment counts
# Outputs  tables/{GST_bam_qc.tsv,GST_length_distribution.tsv.gz,
#          fragment_counts.tsv.gz,fragment_library_ratios.tsv.gz,
#          fragment_contrasts.tsv,fragment_changes.tsv}
#          and alternative sign subsets under spatial/{packed,exact}
# Working directory  research/R. Rscript 66_noncg/section_66n4_fragment_effects.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/GST_fragments.R")
source("66_noncg/spatial_assays.R")
source("66_noncg/library_ratios.R")
setDTthreads(1L)
out <- "66_noncg/tables"
catalog <- gst_catalog()
metadata <- catalog[,.(track,batch,replicate,stage,condition,role)]
library_keys <- c("track","batch","replicate","stage","condition","role")
groups <- c("assay","group","subset","span","counting",library_keys)

# 66n4.1  The genome-wide midpoint denominator counts each template once
# A fragment can occur more than once in overlapping selected intervals.
# Save original library totals and the full clipped length histograms.
qc <- histogram <- counts <- list()
for (id in catalog$track) {
    detail <- readRDS(file.path(gst_fragment_dir,paste0(id,".rds")))
    qc[[id]] <- detail$report
    histogram[[id]] <- data.table(track = id,bp = 0:1000,fragments = detail$histogram)
    x <- readRDS(file.path(gst_fragment_dir,paste0(id,"_counts.rds")))$counts
    counts[[id]] <- x
}
raw <- rbindlist(qc)
distribution <- rbindlist(histogram)
all <- metadata[rbindlist(counts),on = "track"]
stopifnot(!anyNA(all$role),all(raw$proper_autosomal == 2*raw$positive_tlen))
print(raw[,.(n = .N,alignments = sum(all),fragments = sum(positive_tlen),unique_pairs = sum(unique_fragments))])
write_precise(raw,file.path(out,"GST_bam_qc.tsv"))
write_precise(distribution,file.path(out,"GST_length_distribution.tsv.gz"))

# 66n4.2  First divide by the summed interval width in base pairs
# For motifs use high minus low in the same library. For ATAC compare
# the loss group to all other nonsignificant regions without subsetting.
paired_rows <- function(x,left,right,name) {
    columns <- setdiff(groups,"group")
    a <- x[group == left]
    b <- x[group == right]
    stopifnot(!anyDuplicated(a,by = columns),!anyDuplicated(b,by = columns))
    pair <- merge(a,b,by = columns)
    stopifnot(nrow(pair) == nrow(a),nrow(pair) == nrow(b))
    result <- pair[,..columns]
    result[, `:=`(group = name,log2ratio = pair$log2ratio.x-pair$log2ratio.y)]
    result
}
ratios <- function(d) {
    d[, density := n_frags/width]
    stopifnot(!anyDuplicated(d,by = c(groups,"kind")))
    y <- dcast(d,assay + group + subset + span + counting + track + batch + replicate +
                     stage + condition + role ~ kind,value.var = "density")
    stopifnot(all(y$center > 0 & y$flank > 0))
    y[,log2ratio := log2(center/flank)]
    motif <- paired_rows(y[assay == "motif"],"high","low","high_minus_low")
    atac <- paired_rows(y[assay == "ATAC" & subset == "all"],"loss","other","loss_minus_other")
    rbind(y,motif,atac,fill = TRUE)
}

# 66n4.3  Correct for preparation across the primary libraries
# Separate adult batches are retained for the complete ATAC set. The
# optional pair test uses matching replicate numbers within each batch.
fragment_fit <- function(x) {
    x[,{
        sub <- .SD
        panels <- list(primary = sub[role == "primary"])
        if (.BY$stage == "adult" && .BY$subset == "all") panels <- c(panels,split(sub,sub$batch))
        rbindlist(lapply(panels,test_library_ratio),idcol = "batch")
    },by = .(assay,group,subset,span,counting,stage)]
}
fitted <- list()
for (version_id in spatial_versions) {
    destination <- spatial_output(version_id)
    panel <- all[version == version_id,!"version"]
    write_precise(panel,file.path(destination,"fragment_counts.tsv.gz"))
    observations <- ratios(panel)
    models <- fragment_fit(observations)
    print(models[stage == "adult" & batch == "primary" & counting == "map30_unique" &
                  ((assay == "ATAC" & subset == "all" & group == "loss") |
                  (assay == "motif" & subset == "main" & group == "high_minus_low")),
                 .(assay,span,group,diff_log2ratio,ci95_low,ci95_high)])
    write_precise(observations,file.path(destination,"fragment_library_ratios.tsv.gz"))
    write_precise(models,file.path(destination,"fragment_contrasts.tsv"))
    fitted[[version_id]] <- models
}

# 66n4.4  Compare the early and final DNA sign assignments for bothup
# All other interval sets must have identical counts and coefficients.
reference <- fitted$historical
fields <- c("assay","group","subset","span","counting","stage","batch")
impact <- rbindlist(lapply(spatial_versions[-1L],function(version) {
    x <- merge(reference,fitted[[version]],by = fields,suffixes = c("_first","_revised"))
    stopifnot(nrow(x) == nrow(reference),all(x[subset != "bothup",diff_log2ratio_first == diff_log2ratio_revised]))
    x[, `:=`(parent = version,delta = diff_log2ratio_revised - diff_log2ratio_first,
       sign_changed = sign(diff_log2ratio_revised) != sign(diff_log2ratio_first),
       interval_changed = (ci95_low_first > 0) != (ci95_low_revised > 0) |
                    (ci95_high_first < 0) != (ci95_high_revised < 0))]
    x[subset == "bothup"]
}))
print(impact[,.(n = .N,signs = sum(sign_changed),intervals = sum(interval_changed),max_abs = max(abs(delta))),by = parent])
write_precise(impact,file.path(out,"fragment_changes.tsv"))
cat("Saved all preparation, length, duplicate and assignment sensitivities in",out,"\n")
