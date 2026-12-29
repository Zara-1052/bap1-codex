# 24_normalization/section_24nf_percentile_scales.R
# Do the lab percentile rule and the displayed signal imply the same offset?
# Unit is a library and the 99th percentile of its fragment-bin coverage.
# Inputs are 24nc coverage histograms, 24m and 02b signal grids.
# Outputs are tables/lab_percentile*.tsv, track_ids.tsv, coverage_p99.tsv
# and separate panels isolating the mask, rounding and registration changes.
# Working directory is research/R
# Rscript 24_normalization/section_24nf_percentile_scales.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/bin_matrices.R")
source("24_offsets/height_distributions.R")
root <- peak_result_dir("24_normalization","tables")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
identities <- fread("24_scale/tables/identity/native_totals.tsv",integer64="double")[mark!="atac"]
roster <- fread("24_scale/tables/track_totals.tsv",integer64="double")
np <- reticulate::import("numpy",convert=FALSE)

# 24nf.1  Recover the plotted-track scale before comparing methods ----
# This review summed a contiguous array in float32 for each chromosome,
# then added chromosomes as doubles. The earlier 24a strided sum had a
# different rounding path. Preserve the number-based H3K27me3 label and
# the profile-based identity from 24l in separate columns.
traces <- list()
for (chr in mouse_autosomes) {
  readable <- readRDS(file.path(root,"masks",paste0("adult_",chr,".rds")))$readable
  entries <- lapply(seq_len(nrow(identities)),function(i) {
    y <- as.numeric(read_track(chr,identities$track[i],bins))[readable]
    single <- as.numeric(reticulate::py_to_r(np$sum(np$asarray(y,dtype="float32"),dtype="float32")))
    data.table(chrom=chr,id=identities$track[i],single=50*single,double=50*sum(y))
  })
  traces[[chr]] <- rbindlist(entries)
  cat(chr,"scaled track totals measured\n")
}
trace <- rbindlist(traces)
write_precise(trace,file.path(root,"track_total_chromosomes.tsv"))
ids <- trace[,.(single=sum(single),double=sum(double)),by=id]
ids[,name:=roster$before[match(id,roster$name)]]
ids[,registered:=identities$library[match(id,identities$track)]]
ids[,path:=identities$path[match(id,identities$track)]]
stopifnot(!anyDuplicated(ids$name),setequal(ids$name,ids$registered))
print(ids[name!=registered])
write_precise(ids,file.path(root,"track_ids.tsv"))

# 24nf.2  Count bins tied at the percentile ----
# In the ESC series the percentile is often only three fragments.
# A single-count step is then a substantial fraction of the estimator.
profiles <- list()
for (release in names(suffixes)) {
  library_counts <- fread(table_file(root,"library_counts",release),na.strings="NA")
  group <- unique(library_counts[mark!="input",.(system,mark)])
  tables <- list()
  for (i in seq_len(nrow(group))) {
    tissue <- group$system[i]
    assay <- group$mark[i]
    panel <- readRDS(matrix_file(root,tissue,assay,release))
    hist <- panel$coverage$hist
    data <- hist[,{
      q <- quantiles(.SD,.99)
      share <- if (q==floor(q)) sum(bins[height==q])/sum(bins) else NA_real_
      .(p99_cov=q,kept_bins=sum(bins),frac_bins_at_p99=share)
    },by=.(name,mask)]
    data[,a_lab_frag:=log2(library_counts$N[match(name,library_counts$name)])-log2(p99_cov)]
    data[,`:=`(system=tissue,mark=assay,release=release)]
    tables[[i]] <- data
  }
  full <- rbindlist(tables)
  profiles[[release]] <- full
  original <- full[mask=="historical",!c("mask","release")]
  if (release=="main") {
    original[,track:=ids$path[match(name,ids$name)]]
    original[,track_total:=ids$single[match(name,ids$name)]]
    original[,a_lab_track:=log2(track_total)]
  }
  write_precise(original,table_file(root,"lab_percentile",release))
}
all_panels <- rbindlist(profiles)
write_precise(all_panels,file.path(root,"coverage_p99.tsv"))

# 24nf.3  Quantify one change at a time ----
# A strictly chromosome-clipped half-open mask is the direct repair
# for the past-chromosome entry. The lab-end alternative additionally
# includes the right boundary bin, as in the actual percentile script.
changed <- dcast(all_panels,release+system+mark+name~mask,value.var=c("kept_bins","p99_cov","a_lab_frag"))
print(changed[system=="adult",.(changed_support=sum(kept_bins_historical!=kept_bins_clipped),
   changed_p99=sum(p99_cov_historical!=p99_cov_clipped),
   lab_end_p99=sum(p99_cov_historical!=p99_cov_lab_end)),by=release])
write_precise(changed,file.path(root,"mask_sensitivity.tsv"))
lab <- fread(table_file(root,"lab_percentile","main"),na.strings="NA")
for (scenario in c("rounding","registered","combined")) {
  adjusted <- copy(lab)
  index <- match(lab$name,if (scenario=="rounding") ids$name else ids$registered)
  adjusted[,track:=ids$path[index]]
  adjusted[,track_total:=if (scenario=="registered") ids$single[index] else ids$double[index]]
  adjusted[,a_lab_track:=log2(track_total)]
  if (scenario=="combined") {
    clipped <- all_panels[release=="main" & system=="adult" & mask=="clipped"]
    adjusted[clipped,on="name",`:=`(kept_bins=i.kept_bins,p99_cov=i.p99_cov,
                  frac_bins_at_p99=i.frac_bins_at_p99,a_lab_frag=i.a_lab_frag)]
  }
  write_precise(adjusted,file.path(root,paste0("lab_percentile_",scenario,".tsv")))
}
cat("Saved plotted and fragment-derived normalization factors in",root,"\n")

