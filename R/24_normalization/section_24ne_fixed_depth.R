# 24_normalization/section_24ne_fixed_depth.R
# Does an upper percentile resolve individual libraries at ESC-like depth?
# Unit is a 50 bp bin hit by at least one fragment in one assay.
# Inputs are 24na registrations, original public adult fragments and
# the two-animal-pair ESC H2AK119ub retained Parquets. Outputs are
# tables/independent/p99_low_depth.tsv and fixed_draws/ per-library draws.
# Working directory is research/R
# Rscript 24_normalization/section_24ne_fixed_depth.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/endpoint_counts.R")
source("24_offsets/height_distributions.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"independent")
dir.create(file.path(out,"fixed_draws"),showWarnings=FALSE,recursive=TRUE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
sizes <- fread("24_offsets/tables/mask_counts.tsv")[chrom!="chrX"]
samples <- fread(file.path(root,"libraries.tsv"),na.strings="NA")[mark=="H2AK119ub"]
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(1L)
target <- 1450000L

# 24ne.1  Keep a fixed number of fragments without replacement ----
# Unlike the three probability-based thinnings, this check advances
# one PCG64 stream across libraries and omits the laboratory mask.
summary <- list()
for (kind in c("esc","adult")) {
  libraries <- samples[system==kind]
  tag <- if (kind=="esc") "esc_H2AK119ub" else "adult_H2AK119ub_thinned_1.45M_seed1_no_lab_mask"
  observed <- setNames(lapply(sizes$bins,logical),sizes$chrom)
  distributions <- list()
  for (i in seq_len(nrow(libraries))) {
    library <- libraries[i]
    if (kind=="adult") {
      all <- usable_fragments(library)$data
      chosen <- as.integer(reticulate::py_to_r(rng$choice(as.integer(nrow(all)),target,replace=FALSE)))
      stopifnot(length(chosen)==target,!anyDuplicated(chosen),max(chosen)<nrow(all))
      saveRDS(chosen,file.path(out,"fixed_draws",paste0(library$run,".rds")))
      f <- all[chosen+1L]
    } else {
      path <- file.path(work,"retained/polycomb/conway/full/aligned",paste0(library$run,".parquet"))
      f <- as.data.table(read_parquet(path,c("ch","left","span")))[ch %in% 1:19]
    }
    bins <- list()
    for (j in 1:19) {
      chr <- mouse_autosomes[j]
      height <- span_coverage(f[ch==j],as.integer(sizes$bins[j]))
      observed[[chr]] <- observed[[chr]] | height>0L
      bins[[chr]] <- frequency(height[height>0L])
    }
    distributions[[library$name]] <- rbindlist(bins)
    cat(library$name,nrow(f),"retained before counting\n")
  }

  # 24ne.2  Put zeros into each library at positive bins in its peers ----
  included <- sum(vapply(observed,sum,numeric(1L)))
  for (library_name in names(distributions)) {
    h <- distributions[[library_name]]
    missing <- included-sum(h$bins)
    stopifnot(missing>=0L)
    h <- rbind(h,data.table(height=0L,bins=missing))
    summary[[library_name]] <- data.table(set=tag,name=library_name,p99=quantiles(h,.99))
  }
}
table <- rbindlist(summary)
print(table)
write_precise(table,file.path(out,"p99_low_depth.tsv"))
cat("Saved fixed-depth diagnostic in",out,"\n")

