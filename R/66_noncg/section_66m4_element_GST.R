# 66_noncg/section_66m4_element_GST.R
# Does the GST ratio between a center and its flanks change with genotype?
# Unit  one GST library per selected assay, direction and subset
# Inputs  66m1 GST measurements and 66h3 batch and label comparison
# Outputs  tables/spatial_GST_{libraries,contrasts,tests,locus}.tsv and
#          both corrected versions under 66_noncg/spatial/{packed,exact}/
# Working directory  research/R. Rscript 66_noncg/section_66m4_element_GST.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/spatial_assays.R")
source("66_noncg/library_ratios.R")
setDTthreads(1L)
profiles <- readRDS(file.path(spatial_root,"GST.rds"))
signal <- profiles$signal
meta <- profiles$tracks[,.(track,stage,condition,batch,role,replicate)]
zones <- c("core","inner","flank")
adults <- meta$stage == "adult"
libraries <- list(primary = adults & meta$role == "primary",
                  "250724" = adults & meta$batch == "250724","250917" = adults & meta$batch == "250917")
stopifnot(all(vapply(signal,function(y) identical(colnames(y),meta$track),TRUE)))

# 66m4.1  Preserve both ways of averaging the signals
# The log ratio of the two condition means and the genotype difference
# in within-library log ratios need not agree. The latter is paired by
# library, and the preparation-specific estimates remain distinct.
gst_profiles <- function(groups) {
    values <- rbindlist(lapply(groups,function(g) {
        means <- lapply(signal,function(y) colMeans(y[g$id+1L,,drop = FALSE]))
        cbind(g$info,meta,as.data.table(means))
    }))
    keys <- c("assay","group","subset","n","stage")
    profiles <- values[,{
        panels <- c(list(primary = .SD[role == "primary"]),split(.SD,.SD$batch))
        rbindlist(lapply(panels,function(panel) {
            y <- as.matrix(panel[,..zones])
            mut <- panel$condition == "mut"
            stopifnot(sum(mut)*2L == nrow(y))
            change <- log2((colMeans(y[mut,,drop = FALSE])+.25) / (colMeans(y[!mut,,drop = FALSE])+.25))
            spatial <- log2((panel$core + .25) / (panel$flank + .25))
            cbind(data.table(n_per_genotype = sum(mut)),as.data.table(as.list(change)),
                  core_minus_flank_library = mean(spatial[mut]) - mean(spatial[!mut]))
        }),idcol = "batch")
    },by = keys]
    list(libraries = values,profiles = profiles)
}

# 66m4.2  Model individual preparation effects with and without a reference
# The reference subtracts the same library's other-site value only for
# the full population. These log ratios omit the pseudocount altogether.
test_gst <- function(values) {
    d <- copy(values)
    stopifnot(all(d$core > 0),all(d$flank > 0))
    d[, `:=`(log2ratio = log2(core/flank),log2core = log2(core),log2flank = log2(flank))]
    controls <- d[group == "other" & subset == "all"]
    d[group != "other",{
        sub <- .SD
        assay_name <- .BY$assay
        age <- .BY$stage
        whole <- .BY$subset == "all"
        panels <- c(list(primary = sub[role == "primary"]),split(sub,sub$batch))
        rbindlist(lapply(panels,function(x) {
            reference <- controls[assay == assay_name & stage == age]
            reference <- reference[match(x$track,track)]
            stopifnot(identical(reference$track,x$track))
            compare <- list()
            for (label in c("log2ratio","log2core","log2flank")) {
                for (relative in if (whole) c(FALSE,TRUE) else FALSE) {
                    value <- x[[label]]
                    if (relative) value <- value - reference[[label]]
                    observed <- copy(x)
                    observed[,log2ratio := value]
                    compare[[paste(label,relative)]] <- cbind(data.table(quantity = label,relative_to_other = relative),
                                                          test_library_ratio(observed))
                }
            }
            rbindlist(compare)
        }),idcol = "batch")
    },by = .(assay,group,subset,n,stage)]
}

# 66m4.3  At each ATAC summit, change the signal offset before taking logs
# Count exact signs and retain the medians of the per-locus differences.
gst_locus <- function(groups) {
    rows <- list()
    for (batch_id in names(libraries)) {
        take <- libraries[[batch_id]]
        ctrl <- which(take & meta$condition == "ctrl")
        mut <- which(take & meta$condition == "mut")
        for (pc in c(.1,.25,1)) {
            change <- function(y) log2((rowMeans(y[,mut,drop = FALSE])+pc) / (rowMeans(y[,ctrl,drop = FALSE])+pc))
            core <- change(signal$core)
            flank <- change(signal$flank)
            rows[[paste(batch_id,pc)]] <- rbindlist(lapply(groups,function(g) {
                if (g$info$assay != "atac") return(NULL)
                a <- core[g$id+1L]
                b <- flank[g$id+1L]
                cbind(g$info,data.table(batch = batch_id,pseudocount = pc,mean_core = mean(a),mean_flank = mean(b),
                    median_core = median(a),median_flank = median(b),median_diff = median(a-b),
                    core_up_n = sum(a > 0),flank_up_n = sum(b > 0),flank_exceeds_core_n = sum(a < b),
                    both_rise_n = sum(a > 0 & b > 0)))
            }))
        }
    }
    rbindlist(rows)
}
for (version in spatial_versions) {
    groups <- spatial_groups(version)
    folder <- spatial_output(version)
    profile <- gst_profiles(groups)
    tests <- test_gst(profile$libraries)
    locus <- gst_locus(groups)
    print(tests[assay == "atac" & group == "loss" & stage == "adult" & subset == "all" & batch == "primary",
           .(quantity,relative_to_other,n,diff_log2ratio,ci95_low,ci95_high)])
    write_precise(profile$libraries,file.path(folder,"spatial_GST_libraries.tsv"))
    write_precise(profile$profiles,file.path(folder,"spatial_GST_contrasts.tsv"))
    write_precise(tests,file.path(folder,"spatial_GST_tests.tsv"))
    write_precise(locus,file.path(folder,"spatial_GST_locus.tsv"))
    cat("Saved the",version,"GST panel and library comparisons in",folder,"\n")
}
