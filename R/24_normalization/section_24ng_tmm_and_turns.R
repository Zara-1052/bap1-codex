# 24_normalization/section_24ng_tmm_and_turns.R
# Do robust count factors and a coverage-distribution factor agree?
# Unit is one library in a system, mark and depth release.
# Inputs are the 24nc count matrices and territory fractions.
# Outputs are tables/r_factors*.tsv, tables/turns/ profiles, turning points
# and TMM membership masks for each release.
# Working directory is research/R
# Rscript 24_normalization/section_24ng_tmm_and_turns.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/bin_matrices.R")
source("24_normalization/spike_free.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"turns")
dir.create(out,showWarnings=FALSE)
releases <- names(suffixes)
requested <- Sys.getenv("BAP1_NORM_RELEASE")
if (nzchar(requested)) releases <- strsplit(requested,",",fixed=TRUE)[[1L]]
stopifnot(all(releases %in% names(suffixes)))
cat("edgeR",as.character(packageVersion("edgeR")),"\n")

# 24ng.1  Express TMM as a log2 multiplier relative to readable depth ----
# For peaks the denominator can be all readable midpoints or the column
# sum of peaks. The latter changes the implied effective library size.
tmm_multiplier <- function(counts,N,library_size=N) {
  y <- edgeR::DGEList(counts=counts,lib.size=library_size)
  y <- edgeR::calcNormFactors(y,method="TMM")
  log2(N/(library_size*y$samples$norm.factors))
}

# 24ng.2  Inspect one case, then repeat within each comparable panel ----
for (release in releases) {
  roster <- fread(table_file(root,"library_counts",release),colClasses=list(character="unit"))
  groups <- unique(roster[mark!="input",.(system,mark)])
  factors <- list()
  for (i in seq_len(nrow(groups))) {
    tissue <- groups$system[i]
    assay <- groups$mark[i]
    sub <- roster[system==tissue & mark==assay]
    key <- paste0(tissue,"_",assay,suffixes[[release]])
    x <- readRDS(matrix_file(root,tissue,assay,release))
    grid <- readRDS(bin_file(root,tissue))
    stopifnot(identical(colnames(x$peaks),sub$name),identical(colnames(x$kb10),sub$name),
              identical(colnames(x$kb),sub$name))
    N <- setNames(sub$N,sub$name)
    used_peaks <- rowSums(x$peaks)>0L
    used_ten <- grid$kb10$rf>=.5 & rowSums(x$kb10)>0L
    free <- used_ten & grid$kb10$peakfree
    used_one <- grid$kb$rf>=.5
    if (i==1L) {
      print(head(x$peaks[used_peaks,,drop=FALSE],3L))
      print(grid$kb10[which(used_ten & !free)[1:3]])
      print(grid$kb10[which(free)[1:3]])
    }
    pk <- x$peaks[used_peaks,,drop=FALSE]
    peak_scale <- tmm_multiplier(pk,N)
    within_peaks <- tmm_multiplier(pk,N,colSums(x$peaks))
    bin_scale <- tmm_multiplier(x$kb10[used_ten,,drop=FALSE],N)
    peak_free_scale <- tmm_multiplier(x$kb10[free,,drop=FALSE],N)

    # 24ng.3  Estimate the slope between two automatic turning points ----
    # The horizontal coordinate is CPM per kb. The ordinate is the
    # fraction of reads accumulated up to that coverage. See spike_free.R
    # for the filtering, tail handling and definition of each turn.
    curve <- cumulative_read_fraction(x$kb[used_one,,drop=FALSE],1000L)
    turns <- spike_free_factors(curve)
    stopifnot(identical(turns$name,sub$name))
    cat(key,"1 kb windows",sum(used_one),"QC statuses\n")
    print(turns[,.(name,TURNS,SLOPE,QC,fallback)])
    saveRDS(list(profile=curve,turns=turns,peaks=used_peaks,kb10=used_ten,
                 free=free,kb=used_one),file.path(out,paste0(key,".rds")))
    factors[[key]] <- data.table(name=sub$name,system=tissue,mark=assay,
         a_M3_tmm_peaks=peak_scale,a_M3r_tmm_peaks_rip=within_peaks,
         a_M4a_tmm_bins10k=bin_scale,a_M4b_tmm_bins10k_peakfree=peak_free_scale,
         a_M7_csif=turns$a,csif_QC=turns$QC,csif_SF=turns$SF,csif_TURNS=turns$TURNS,
         n_peaks_used=sum(used_peaks),n_bins10k=sum(used_ten),n_bins10k_peakfree=sum(free),
         n_bins1k=sum(used_one))
  }
  write_precise(rbindlist(factors),table_file(root,"r_factors",release))
}
cat("Saved count and turning-point factors in",root,"\n")

