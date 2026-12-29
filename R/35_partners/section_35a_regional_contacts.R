# 35_partners/section_35a_regional_contacts.R
# Which pairs of 25 kb regions contact more often than expected at that separation?
# Unit  a within-chromosome pair of regions measured in one Hi-C library
# Inputs  32b raw 5 kb diagonals, 32h raw and ICE visibility weights
# Outputs  35_partners/tables/band25/{age}_{method}_{chromosome}.rds
#          and tables/band25_{age}_{method}.tsv.gz
# Working directory  research/R. Rscript 35_partners/section_35a_regional_contacts.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/regions.R")
out <- "35_partners/tables"
folder <- file.path(out,"band25")
dir.create(folder,recursive = TRUE,showWarnings = FALSE)
source_root <- "32_promoters/tables"
stages <- c("P13","adult")
methods <- c("ice","raw")
age_option <- Sys.getenv("PARTNER_AGE","both")
if (age_option != "both") stages <- match.arg(age_option,stages)
np <- reticulate::import("numpy",convert = FALSE)

# 35a.1  Compare the same input pixels with raw and balanced weights ------
# Use the six-library common visibility requirement and the union mask.
# For ICE the saved weights are reciprocals of hictk's native factors.
# A region needs four or five usable child bins at each end.
for (age in stages) {
    inputs <- setNames(lapply(methods,function(method) {
        readRDS(file.path(source_root,"contacts",paste0(age,"_",method,"_weights.rds")))
    }),methods)
    summary <- list()
    for (ch in chromosomes) {
        selections <- lapply(inputs,function(data) data[chrom == ch])
        n <- nrow(selections$ice) %/% 5L
        stopifnot(nrow(selections$ice) == nrow(selections$raw))
        # Row i of a completed 25 kb matrix represents [start, start + 25000).
        # A column is an offset, never the genomic position of the target.
        positions <- (seq_len(n) - 1L) * 25000L
        profiles <- lapply(methods,function(method) array(NA_real_,c(n,80L,6L),
                                   dimnames = list(NULL,as.character(separations),contact_samples)))
        names(profiles) <- methods
        records <- checks <- child <- list()
        for (sample in contact_samples) {
            path <- file.path(source_root,"maps",paste0(age,"_",sample,"_",ch,".rds"))
            counts <- readRDS(path)
            for (method in methods) {
                bins <- selections[[method]]
                stopifnot(all(bins$start == (seq_len(nrow(counts)) - 1L)*5000L))
                w <- bins[[paste0(sample,"_weight")]] * bins$valid
                observed <- average_contacts(counts,w,bins$valid,np)
                profiles[[method]][, ,sample] <- observed$oe
                child[[method]] <- observed$child_count
                key <- paste(method,sample)
                records[[key]] <- data.table(age,method,chrom = ch,sample,bp = separations*25000L,
                                           n = observed$n,expectation = observed$expected)
                checks[[key]] <- cbind(age = age,method = method,chrom = ch,sample = sample,observed$checks)
                if (ch == "chr1" && sample == "ctrl_M1") {
                    print(records[[key]][1:3])
                    print(checks[[key]][1:3])
                }
            }
        }
        # 35a.2  Retain missing positions and the calibration behind each ratio
        # Missingness is common to all libraries. A valid zero stays zero.
        rates <- rbindlist(records)
        examples <- rbindlist(checks)
        for (label in methods) {
            signal <- profiles[[label]]
            available <- is.finite(signal[, ,1L])
            for (i in 2:6) stopifnot(identical(available,is.finite(signal[, ,i])))
            product <- list(age = age,method = label,chrom = ch,start = positions,oe = signal,
                        usable_children = child[[label]],references = rates[method == label],
                        checks = examples[method == label])
            saveRDS(product,contact_file(age,label,ch,folder))
            cat("Saved",age,label,ch,sum(available),"valid positions at 80 separations\n")
        }
        summary[[ch]] <- rates
    }
    table <- rbindlist(summary)
    for (label in methods) write_precise(table[method == label],
                       file.path(out,paste0("band25_",age,"_",label,".tsv.gz")))
}
cat("Saved all requested age panels under",folder,"\n")
