# 18_local_rna/section_18k3_exact_ties.R
# Are apparent positive changes in log ratios really ties in the fragment totals?
# Unit    A matched library pair in an equal-tile comparison between two chromatin groups
# Inputs  18j,k,k2 tile counts, group data, sample factors, 10c raw and 17b autosomal depths
# Outputs 18_local_rna/tables/{tile_log_ties.tsv,tile_effects_exact.tsv.gz}
#         and 18_local_rna/historical/tile_effects.tsv.gz
# From research/R in mariner_env run   Rscript 18_local_rna/section_18k3_exact_ties.R

source("shared/formats.R")
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/tile_groups.R")
out <- "18_local_rna/tables"
hist <- "18_local_rna/historical"
dir.create(hist,showWarnings = FALSE)
x <- tile_panel(out)
values <- readRDS(file.path(out,"tile_rna.rds"))
native <- read.delim(file.path(out,"tile_effects.tsv.gz"),colClasses = c(split = "character"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
subsets <- tile_subsets(x)
flags <- tile_flags(x)
np <- reticulate::import("numpy",convert = FALSE)
pd <- reticulate::import("pandas",convert = FALSE)
io <- reticulate::import("io",convert = FALSE)

# 18k3.1  Reconstruct the source's scale calculation and decimal import
# Processed depth was scaled in accession order before the paired table
# was written and read. Unique fragment depth was added after that step.
qc <- read.delim("10_rna/tables/public_salmon_qc.tsv")
raw <- qc$processed_pairs[match(meta$public_name,qc$public_name)]
depth <- raw/reticulate::py_to_r(np$exp(np$mean(np$log(as.numeric(raw[order(meta$accession)])))))
scale_table <- pd$DataFrame(reticulate::dict(depth_factor = depth,size_factor = meta$size_factor))
decoded <- reticulate::py_to_r(pd$read_csv(io$StringIO(scale_table$to_csv(index = FALSE))))
meta$depth_factor <- decoded$depth_factor
meta$size_factor <- decoded$size_factor
unique_pairs <- read.delim(file.path(out,"tile_bam_qc.tsv"))
n <- unique_pairs$genomic_fragments[match(meta$public_name,unique_pairs$sample)]
meta$unique_factor <- n/reticulate::py_to_r(np$exp(np$mean(np$log(as.numeric(n)))))
original_log <- function(counts,scale) {
  usable <- colSums(!is.na(counts))
  counts[is.na(counts)] <- 0
  z <- np$ascontiguousarray(scaled(counts,scale))
  total <- array_from_file(np$sum(z,axis = 0L))
  average <- total/usable
  average[is.na(average) | average <= 0] <- NA_real_
  array_from_file(np$log2(average))
}

# 18k3.2  Find exact ties using integer count products before evaluating logs
# The factors and group denominators cancel within the matched contrast.
# This test applies to equal-tile weights and raw integer numerator counts.
# Near-zero observations alone never trigger the correction.
old <- fixed <- native
metrics <- c("frag_logmean","junction_logmean","host_frag_logmean","anti_frag_logmean")
eligible <- which(native$unit == "tile" & !is.na(native$n_ref) & native$metric %in% metrics)
settings <- split(eligible,interaction(native$split[eligible],native$direction[eligible],
                  native$subset[eligible],native$flag[eligible],drop = TRUE))
events <- list()
for (rows in settings) {
  label <- native[rows[1], ]
  names_in_order <- strsplit(label$flag,"_minus_",fixed = TRUE)[[1]]
  mask <- x[[paste0(label$direction,label$split)]] & subsets[[label$subset]]
  i <- which(mask & flags[[names_in_order[1]]])
  j <- which(mask & flags[[names_in_order[2]]])
  stopifnot(length(i) == label$n,length(j) == label$n_ref)
  for (metric in metrics) {
    key <- sub("_logmean$","",metric)
    first <- values[[key]][i, ,drop = FALSE]
    second <- values[[key]][j, ,drop = FALSE]
    a <- as.numeric(colSums(first,na.rm = TRUE))
    b <- as.numeric(colSums(second,na.rm = TRUE))
    lhs <- a[mut_col]*b[ctrl_col]
    rhs <- a[ctrl_col]*b[mut_col]
    stopifnot(all(lhs < 2^53),all(rhs < 2^53))
    tie <- which(lhs == rhs & lhs > 0)
    if (!length(tie)) next
    for (row in rows[native$metric[rows] == metric]) {
      scale <- native$normalization[row]
      z <- original_log(first,meta[[scale]])-original_log(second,meta[[scale]])
      delta <- z[mut_col]-z[ctrl_col]
      historical <- paired_effects(matrix(z,1,dimnames = list(metric,NULL)))
      old[row,names(historical)] <- historical
      corrected <- delta
      corrected[tie] <- 0
      valid <- corrected[is.finite(corrected)]
      fixed$n_positive[row] <- sum(valid > 0)
      if (length(valid) >= 2L) {
        half <- qt(.975,length(valid)-1L)*sd(valid)/sqrt(length(valid))
        fixed[row,c("effect","lo","hi")] <- mean(valid)+c(0,-half,half)
      }
      events[[length(events)+1L]] <- data.frame(label[c("split","direction","subset","flag")],
        metric,normalization = scale,pair = tie,first_ctrl = a[ctrl_col[tie]],first_mut = a[mut_col[tie]],
        second_ctrl = b[ctrl_col[tie]],second_mut = b[mut_col[tie]],product = lhs[tie],
        historical_delta = delta[tie],corrected_delta = 0,old_positive = old$n_positive[row],
        native_positive = native$n_positive[row],exact_positive = fixed$n_positive[row],
        effect_difference = fixed$effect[row]-old$effect[row],
        low_difference = fixed$lo[row]-old$lo[row],high_difference = fixed$hi[row]-old$hi[row],row.names = NULL)
    }
  }
}
ties <- do.call(rbind,events)
print(ties)
cat(sum(old$n_positive != fixed$n_positive),"positive-pair counts corrected in",nrow(fixed),"rows\n")
readr::write_tsv(ties,file.path(out,"tile_log_ties.tsv"),num_threads = 1)
readr::write_tsv(old,file.path(hist,"tile_effects.tsv.gz"),num_threads = 1)
readr::write_tsv(fixed,file.path(out,"tile_effects_exact.tsv.gz"),num_threads = 1)
cat("Saved historical and corrected counts to",hist,"and",out,"\n")
