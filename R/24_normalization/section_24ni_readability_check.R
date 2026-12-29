# 24_normalization/section_24ni_readability_check.R
# Which differences come from peak eligibility or the far-background mask?
# Unit is one matched library, peak, or fixed genomic bin.
# Inputs are both independent 24nd counts and the original-definition
# 24nc matrices. Outputs are tables/independent/gate_counts.tsv,
# peak_count_rule_check.tsv, track_totals.tsv, n6_* and TMM comparisons.
# Working directory is research/R
# Rscript 24_normalization/section_24ni_readability_check.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/bin_matrices.R")
source("24_offsets/height_distributions.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"independent")
libs <- fread(file.path(root,"libraries.tsv"),colClasses=list(character="unit"))
primary <- fread(table_file(root,"library_counts","main"))
roster <- fread("24_scale/tables/track_totals.tsv",integer64="double")
native <- fread("24_scale/tables/identity/native_totals.tsv",integer64="double")
groups <- unique(libs[,.(system,mark)])

# 24ni.1  Compare exact midpoints before any fitted scale ----
# The independent class vector omits inaccessible midpoints. It also
# uses direct control BEDs for the 100 kb exclusion. Both changes
# appear below without silently redefining the main mask.
matrix_from_fields <- function(records,column) {
  do.call(cbind,lapply(records,function(x)unlist(lapply(x$counts,"[[",column),use.names=FALSE)))
}
census <- peak_counts <- diagnostics <- list()
for (i in seq_len(nrow(groups))) {
  tissue <- groups$system[i]
  assay <- groups$mark[i]
  release <- if (assay=="H3K36me2") "k36" else "main"
  key <- paste(tissue,assay,sep="_")
  experiments <- libs[system==tissue & mark==assay]
  records <- setNames(lapply(experiments$run,function(id)
              readRDS(file.path(out,"counts",paste0(id,".rds")))),experiments$name)
  measured <- do.call(rbind,lapply(records,"[[","stats"))
  panel <- readRDS(matrix_file(root,tissue,assay,release))
  stopifnot(identical(colnames(panel$kb),experiments$name))
  vectors <- list(kb=matrix_from_fields(records,"kb"),kb10=matrix_from_fields(records,"kb10"),
                  kb100=matrix_from_fields(records,"kb100"),readable_peaks=matrix_from_fields(records,"readable"),
                  peaks=matrix_from_fields(records,"all_mid"))
  for (k in names(vectors)) {
    same <- panel[[k]]==vectors[[k]]
    if (!all(same)) {
      print(head(which(!same,arr.ind=TRUE)))
      stop("Disagreement at ",key," ",k)
    }
    diagnostics[[paste(key,k)]] <- data.table(panel=key,measure=k,compared=length(same),different=sum(!same))
  }
  statistics <- cbind(experiments,as.data.table(measured))
  statistics[,n_loaded:=vapply(records,"[[",integer(1L),"n_loaded")]
  statistics[,n_kept:=vapply(records,"[[",integer(1L),"n_kept")]
  census[[key]] <- statistics
  if (tissue=="adult") {
    peak_counts[[key]] <- data.table(mark=assay,name=experiments$name,
          unit_sum=colSums(panel$peaks),verify_readable_sum=colSums(vectors$readable_peaks),
          verify_allmid_sum=if (assay=="H3K27ac") colSums(vectors$peaks) else NA_real_)
  }
  if (key=="adult_H2AK119ub") {
    # Coverage here was reconstructed during the independent pass.
    separate <- lapply(records,function(r) {
      list(occupied=lapply(r$counts,function(s)s$coverage$occupied),
           histograms=lapply(r$counts,function(s)list(historical=s$coverage$hist)))
    })
    masks <- file.path(root,"masks")
    coverage <- coverage_histogram(separate,masks,"adult")
    result <- coverage$hist[mask=="historical",.(p99=quantiles(.SD,.99)),by=name]
    check <- statistics[,.(name,unit,genotype,N)]
    check[,p99:=result$p99[match(name,result$name)]]
    write_precise(check,file.path(out,"n6_p99.tsv"))
  }
  cat(key,"midpoints and peak counts agree at every position for",nrow(experiments),"libraries\n")
}
data <- rbindlist(census)
comparison <- data[match(primary$name,name)]
stopifnot(identical(comparison$name,primary$name))
difference <- abs(as.matrix(comparison[,..class_names])-as.matrix(primary[,paste0("n_",class_names),with=FALSE]))
stopifnot(all(difference[,1:7]==0),all(comparison$N==primary$N),all(comparison$hox==primary$n_hox))
results <- data.table(name=primary$name,system=primary$system,mark=primary$mark,
         N_mine=comparison$N,N_unit=primary$N,cls_max_absdiff=apply(difference,1L,max),
         hox_mine=comparison$hox,hox_unit=primary$n_hox,
         far100_mine=comparison$far,far100_unit=primary$n_far100)
write_precise(data,file.path(out,"all_counts.tsv"))
write_precise(rbindlist(diagnostics),file.path(out,"matrices_checked.tsv"))
write_precise(results,file.path(out,"gate_counts.tsv"))
write_precise(rbindlist(peak_counts),file.path(out,"peak_count_rule_check.tsv"))

# 24ni.2  Compare peak-level normalizations directly ----
# The H3K27ac peak difference isolates the choice of using all retained
# midpoints or just those passing the readability mask.
panel <- readRDS(matrix_file(root,"adult","H3K27ac","main"))
samples <- data[system=="adult" & mark=="H3K27ac"]
differences <- rbindlist(lapply(c("peaks","readable_peaks"),function(kind) {
  pk <- panel[[kind]]
  y <- edgeR::DGEList(counts=pk[rowSums(pk)>0,,drop=FALSE],lib.size=samples$N)
  values <- -log2(edgeR::calcNormFactors(y,method="TMM")$samples$norm.factors)
  rows <- data.table(unit=samples$unit,genotype=samples$genotype,scale=values)
  rows[,.(rule=kind,S=mean(scale[genotype=="mut"])-mean(scale[genotype=="ctrl"])),by=unit]
}))
print(differences[order(unit)])
print(differences[,.(mean=mean(S)),by=rule])
write_precise(differences,file.path(out,"allmid_tmm.tsv"))
# The earlier check used the numbered plot and the 50 bp mean of the
# actual integral. Preserve the number-based date assignment here.
tracks <- data[system=="adult",.(mark,name)]
tracks[,track:=roster$track[match(name,roster$before)]]
tracks[,track_total:=native$total_readable[match(track,basename(native$path))]]
stopifnot(!anyNA(tracks))
write_precise(tracks,file.path(out,"track_totals.tsv"))

# 24ni.3  Perturb the integer p99 by one count either way ----
check[,a:=log2(N)-log2(p99)]
estimates <- check[,.(S=mean(a[genotype=="mut"])-mean(a[genotype=="ctrl"])),by=unit]
first <- check[unit=="2023-09-27"]
ctrl <- first[genotype=="ctrl"]
mut <- first[genotype=="mut"]
stopifnot(nrow(ctrl)==1L,nrow(mut)==1L)
grid <- CJ(d_mut=-1:1,d_ctrl=-1:1)
grid[,S:=(log2(mut$N)-log2(mut$p99+d_mut))-(log2(ctrl$N)-log2(ctrl$p99+d_ctrl))]
print(grid)
write_precise(grid,file.path(out,"n6_pm1_first_pair.tsv"))
write_precise(estimates,file.path(out,"n6_m2b_by_date.tsv"))
cat("Saved independently measured counts and alternate eligibility results in",out,"\n")

