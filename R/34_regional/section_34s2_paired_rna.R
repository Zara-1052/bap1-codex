# 34_regional/section_34s2_paired_rna.R
# How consistently do the seven age- and sex-matched RNA pairs measure change?
# Unit  a control-mutant pair supplying twelve measurements in each 25 kb bin
# Inputs  34a–c counts, TMM library sizes, log₂ CPM and 34q2 gene coordinates
# Outputs  34_regional/tables/rna_precision_{pairs.tsv,inputs.rds,roundoff.tsv,zero_floor.rds}
# Working directory  research/R. Rscript 34_regional/section_34s2_paired_rna.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_inputs.R")
source("shared/decimal_input.R")
out <- "34_regional/tables"
d <- readRDS(file.path(out,"rna25.rds"))
log_cpm <- as.data.table(tsv_decimal(file.path(out,"rna_bin_logcpm.tsv.gz")))
libraries <- as.data.table(tsv_decimal(file.path(out,"rna_bin_libraries.tsv")))
counts <- fread(file.path(out,"rna_bin_counts.tsv.gz"))
np <- reticulate::import("numpy",convert = FALSE)

# 34s2.1  Match samples by the recorded pair number ----------------------
# Two pairs can share the same age. Keep their separate indices even
# when age and sex repeat. Genotype contrasts are mutant minus control.
control <- 1:7
mutant <- 8:14
stopifnot(identical(libraries$sample,paste0("RNAseqLate",rep(c("Ctrl","Mut"),each = 7L),1:7)),
          all(libraries$age_days[control] == libraries$age_days[mutant]),
          all(libraries$sex[control] == libraries$sex[mutant]))
pairs <- data.table(pair = control,control = libraries$sample[control],mutant = libraries$sample[mutant],
                    age_days = libraries$age_days[control], sex = libraries$sex[control])
print(pairs)
fwrite(pairs,file.path(out,"rna_precision_pairs.tsv"),sep = "\t")
stopifnot(!anyDuplicated(counts,by = bed_keys))
for (field in bed_keys) stopifnot(all(d[[field]] == log_cpm[[field]]))
found <- counts[d,on = bed_keys,which = TRUE]
if (anyNA(found)) {print(d[which(is.na(found))[1], ..bed_keys]);stop("RNA counts missing")}
values <- sweep(as.matrix(counts[found,libraries$sample,with = FALSE]) * 1e6,2L,libraries$effective,"/")
assays <- list(local = as.matrix(log_cpm[,libraries$sample,with = FALSE]))

# 34s2.2  Average neighbors per library before taking a logarithm ---------
# Reuse the physical support convention of 34c. This sensitivity kept
# floating-point residuals of subtracting the focal bin, even when the
# true neighboring count was zero. Record their magnitude separately.
small <- clipped <- list()
for (radius in c(100L,500L)) {
    bp <- radius * 1000L
    neighbors <- matrix(0,nrow(d),ncol(values))
    for (ch in unique(d$chrom)) {
        rows <- which(d$chrom == ch)
        start <- d$start[rows]
        from <- findInterval(start - bp,start,left.open = TRUE)
        to <- findInterval(start + bp,start)
        x <- values[rows, ]
        total <- rbind(0,array_from_file(np$cumsum(np$array(x),axis = 0L,dtype = "float64")))
        neighbors[rows, ] <- (total[to + 1L, ] - total[from + 1L, ] - x) / pmax(1L,to - from - 1L)
    }
    label <- paste0(radius,"kb")
    stopifnot(all(neighbors > -.1))
    small[[label]] <- data.table(radius_kb = radius, below_zero = sum(neighbors < 0),
        minimum = min(neighbors), largest_log_effect = max(abs(log2(neighbors + .1) - log2(pmax(0,neighbors) + .1))))
    assays[[label]] <- array_from_file(np$log2(np$asfortranarray(neighbors + .1)))
    # Counterpart to the nonnegative neighborhood convention in 34c.
    # Save only the affected rows to keep the full comparison compact.
    changed <- which(rowSums(neighbors < 0) > 0)
    clipped[[label]] <- list(rows = changed, values = array_from_file(
        np$log2(np$asfortranarray(pmax(neighbors[changed, ],0) + .1))))
}
write_precise(rbindlist(small),file.path(out,"rna_precision_roundoff.tsv"))

# 34s2.3  Form the square and interaction inside each pair ----------------
# Averaging the seven pair-specific products is a different measurement
# from multiplying a pooled level by a pooled change. Check the linear
# terms against the full-library estimates to catch alignment errors.
tags <- c(local = "cov","100kb" = "near_100","500kb" = "near_500")
terms <- c("level","level_squared","shift","shift_level")
measurements <- array(NA_real_,dim = c(nrow(d),7L,12L),
    dimnames = list(NULL,paste0("pair",control),
                    paste(rep(names(assays),each = length(terms)),terms,sep = "_")))
for (i in seq_along(assays)) {
    x <- assays[[i]]
    level <- (x[,control] + x[,mutant]) / 2
    shift <- x[,mutant] - x[,control]
    stopifnot(max(abs(rowMeans(level) - d[[paste0(tags[i],"_mean")]])) < 1e-7,
              max(abs(rowMeans(shift) - d[[paste0(tags[i],"_change")]])) < 1e-7)
    j <- (i - 1L) * 4L
    measurements[,,j + 1L] <- level
    measurements[,,j + 2L] <- level^2
    measurements[,,j + 3L] <- shift
    measurements[,,j + 4L] <- level * shift
}
# The original array remains unchanged. Recompute all four terms at
# each affected pair for a separate analysis of negative roundoff.
updates <- list()
for (label in names(clipped)) {
    x <- clipped[[label]]$values
    level <- (x[,control] + x[,mutant]) / 2
    shift <- x[,mutant] - x[,control]
    columns <- grep(paste0("^",label,"_"),dimnames(measurements)[[3L]])
    terms_changed <- array(c(level,level^2,shift,level*shift), dim = c(nrow(x),7L,4L))
    updates[[label]] <- list(rows = clipped[[label]]$rows, terms = columns, values = terms_changed)
}
saveRDS(updates,file.path(out,"rna_precision_zero_floor.rds"))
print(measurements[which.max(d$cov_count),,1:4])
saveRDS(list(keys = d[, ..bed_keys],samples = pairs,features = measurements),
        file.path(out,"rna_precision_inputs.rds"))
cat("Saved seven matched RNA pairs at three scales in",out,"\n")
