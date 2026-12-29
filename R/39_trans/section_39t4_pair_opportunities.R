# 39_trans/section_39t4_pair_opportunities.R
# Which zero-contact pairs remain in the denominator of each corner?
# Unit  an ordered pair of signal labels or 20 Mb genomic segments
# Inputs  39t1 label and segment assignments, 39t2 expected-value support
# Outputs  39_trans/tables/saddle/{id}_opportunities.rds
# Working directory  research/R. Rscript 39_trans/section_39t4_pair_opportunities.R

source("39_trans/saddle_inputs.R")
source("39_trans/diagonal_expectations.R")
source("39_trans/saddle_pixels.R")
source("39_trans/saddle_opportunities.R")
data <- readRDS(file.path(folder,"bins.rds"))
blocks <- max(data$positions$segment,na.rm=TRUE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39t4.1  Count the denominator before consulting observed contact totals -
# At every positive separation in the smoothed analysis both the fitted
# count and the smoothed number of available positions must be finite.
# The unsmoothed contrast has its own smaller set of valid diagonals.
opportunities <- function(name) {
    b <- data$maps[[name]]
    labels <- membership(data,name)
    expected <- readRDS(file.path(folder,paste0(name,"_expected.rds")))
    for (d in expected$cis) {
        stopifnot(all(d[lag>=3L,is.finite(smoothed) & smoothed>0]))
    }
    result <- list()
    for (id in names(labels)) {
        label <- labels[[id]]
        near <- near_opportunities(b,label,blocks)
        full <- segment <- raw <- list()
        for (rule in names(mask_indices)) {
            full[[rule]] <- full_opportunities(b,label,near,rule)
        }

        # 39t4.2  Reconcile the block calculation with the class matrix ---
        # Use the same four high and low quantiles first. The wider eight
        # quantiles were used in the earlier version of this figure.
        for (width in c(4L,8L)) {
            group <- as.character(width)
            segment[[group]] <- segment_opportunities(b,label,near,width,blocks)
            raw[[group]] <- unsmoothed_counts(b,label,expected,width)
            classes <- select_classes(label,width)
            for (regime in regimes) {
                z <- full$lab[[regime]]
                y <- segment[[group]][[regime]]
                hh <- sum(z[classes$top,classes$top])
                mixed <- 2*sum(z[classes$top,classes$bottom])
                stopifnot(hh==sum(y$hh),mixed==sum(y$hl),all(y$hh>=0),all(y$hl>=0))
                if (width==4L && id=="K119ub_ctrl") cat(name,regime,hh,"ordered high pairs and",mixed,"mixed\n")
            }
        }
        result[[id]] <- list(full=full,segment=segment,raw=raw)
        cat(name,"counted",id,"opportunities\n")
    }
    saveRDS(result,file.path(folder,paste0(name,"_opportunities.rds")))
    cat("Saved",name,"all denominators in",folder,"\n")
    TRUE
}
ids <- chosen_maps()
done <- parallel::mclapply(ids,opportunities,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed map ",ids[i]," ",done[[i]])
