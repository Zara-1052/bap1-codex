# Per-site adult CG rates, retaining the original four-library float32
# addition order. The CpG position is the zero-based forward cytosine.
source("shared/measurements.R")
adult_cpg <- function(ch, meta) {
    x <- read_sites(ch)
    stopifnot(identical(dimnames(x$milli)[[2]],meta$sample_id))
    ctrl <- which(meta$stage == "adult" & meta$condition == "control")
    mut <- which(meta$stage == "adult" & meta$condition == "mutant")
    stopifnot(length(ctrl) == 4L, length(mut) == 4L)
    good <- rep(TRUE,length(x$pos))
    for (j in c(ctrl,mut)) for (label in c("mc","hmc")) good <- good & !is.na(x$milli[,j,label])
    average <- function(index, name) {
        values <- float32(x$milli[good,index[1],name] / 1000)
        for (id in index[-1]) values <- float32(values + float32(x$milli[good,id,name] / 1000))
        values / length(index)
    }
    z <- data.table::data.table(pos = x$pos[good],
            mc_ctrl = average(ctrl,"mc"),mc_mut = average(mut,"mc"),
            hmc_ctrl = average(ctrl,"hmc"),hmc_mut = average(mut,"hmc"))
    z[, mCG := float32(mc_mut - mc_ctrl)]
    z[, hCG := float32(hmc_mut - hmc_ctrl)]
    z[, modCG := float32(mCG + hCG)]
    stopifnot(!is.unsorted(z$pos,strictly = TRUE), all(abs(z$mCG) <= 1), all(abs(z$hCG) <= 1))
    list(reference = x$pos, complete = z)
}
