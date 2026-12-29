# 66_noncg/section_66s1_laboratory_signal.R
# Why does repeating the merged-signal regressions change R-squared slightly?
# Unit  each original GST peak and each merged mark
# Inputs  66q2 historical coverage and direct extraction, 66q3 GST table
# Outputs  66_noncg/tables/legacy62/{peaks.rds,offsets.tsv,covered.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66s1_laboratory_signal.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy62"
dir.create(out,showWarnings = FALSE)
tracks <- "66_noncg/tables/legacy_tracks"
gst <- readRDS("66_noncg/tables/legacy56/measured.rds")
d <- gst[,.(Chr,Start,End,Fold,FDR,mecp2_class,residual)]
histones <- c("k27me3","k27ac","k119ub","atac","k4me3","k36me3","k27me1")
marks <- c("mecp2","cg_mc","cg_hmc",histones)
canonical <- gst$Chr %in% paste0("chr",c(1:19,"X","Y"))

# 66s1.1  The laboratory offsets precede its final complete-case filter
# All peaks with positive signal can affect the fifth percentile of a
# given track. The later direct check in 66q6 restricts chromosomes first.
offset <- function(v) {
    positive <- v[is.finite(v) & v > 0]
    if (!length(positive)) return(1e-6)
    max(1e-6,quantile(positive,.05))
}
offsets <- records <- list()
for (mark in marks) {
    for (condition in c("ctrl","mut")) {
        name <- paste(mark,condition,sep = "_")
        values <- readRDS(file.path(tracks,paste0(name,".rds")))
        stopifnot(identical(values$rows,which(canonical)),length(values$historical) == nrow(d))
        d[, (name) := values$historical]
        records[[name]] <- d[,.(profile = name, measured = sum(is.finite(get(name))),
            extra_positive = sum(!canonical & get(name) > 0,na.rm = TRUE),
            nonzero = sum(get(name) > 0,na.rm = TRUE), median = median(get(name),na.rm = TRUE))]
    }
    control <- d[[paste0(mark,"_ctrl")]]
    mutant <- d[[paste0(mark,"_mut")]]
    level <- offset(control)
    change <- offset(c(control,mutant))
    restricted_level <- offset(control[canonical])
    restricted_change <- offset(c(control[canonical],mutant[canonical]))
    offsets[[mark]] <- data.table(mark,level,change,restricted_level,restricted_change)
    d[, (paste0(mark,"_ctrl_log")) := log2(control + level)]
    d[, (paste0(mark,"_log2fc")) := log2((mutant + change) / (control + change))]
    d[, (paste0(mark,"_ctrl_log_chr")) := log2(control + restricted_level)]
    d[, (paste0(mark,"_log2fc_chr")) := log2((mutant + restricted_change) / (control + restricted_change))]
}
print(rbindlist(records))
print(rbindlist(offsets))
write_precise(rbindlist(records),file.path(out,"covered.tsv"))
write_precise(rbindlist(offsets),file.path(out,"offsets.tsv"))

# 66s1.2  The response is either the control level or the tested Fold
# The original differential CG-only model omits 5hmCG. The full model
# includes it alongside the seven histone and accessibility fields.
sets <- list(binding = list(response = "mecp2_ctrl_log",CG = c("cg_mc_ctrl_log","cg_hmc_ctrl_log"),
                  chrom = paste0(histones,"_ctrl_log")),
             change = list(response = "Fold",CG = "cg_mc_log2fc",chrom = paste0(histones,"_log2fc")))
sets$binding$full <- c(sets$binding$CG,sets$binding$chrom)
sets$change$full <- c(sets$change$CG,"cg_hmc_log2fc",sets$change$chrom)
for (kind in names(sets)) {
    model <- sets[[kind]]
    required <- c(model$response,model$full)
    include <- complete.cases(d[, ..required])
    stopifnot(identical(include,canonical))
    d[, (paste0(kind,"_valid")) := include]
    cat(kind,sum(include),"complete rows\n")
}
print(d[!binding_valid | !change_valid, .N,by = Chr])
saveRDS(list(peaks = d,models = sets),file.path(out,"peaks.rds"))
cat("Saved all three offset and measurement choices in",out,"\n")
