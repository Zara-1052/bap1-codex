# 65_gst_scale/section_65gs10_peak_provenance.R
# Which adult collections best account for February's reported concentrations?
# Unit    A February autosomal window in each proposed library set.
# Inputs  65ga08 q15 pairs, 65ga02 full exposures and independent 65gs03 reads.
# Outputs 65_gst_scale/tables/ diffbind_provenance.tsv, read_provenance.tsv,
#         concentration_predictions.rds and lab_fold_direction.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs10_peak_provenance.R

source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
lib <- read_gst("library_size.tsv")
regions <- gst_region("feb")
pairs <- gst_counts("feb","q15")
reads <- read_scale("read_windows.rds")
depth <- read_scale("read_sets.tsv")
stopifnot(identical(colnames(pairs),lib$track),identical(colnames(reads),lib$track),
          identical(rownames(reads),as.character(regions$peak_id)),identical(depth$track,lib$track))
adult <- lib$stage=="adult"
groups <- list(fall2025_14=adult & lib$batch %in% c(250724,250917),
    batch250917_10=adult & lib$batch==250917,adult_all_16=adult,batch250724_4=adult & lib$batch==250724)
alternative <- c("diffbind14_250724+250917","b250917_10","adult16","b250724_4")

# 1. A small positive offset keeps a completely empty genotype
# finite in this comparison. The original fragment diagnostic
# excluded a row only when every proposed library was empty.
predictions <- primary <- independent <- list()
for (i in seq_along(groups)) {
  name <- names(groups)[i]
  use <- groups[[i]]
  d <- lib[use,]
  x <- pairs[,use]
  norm <- sweep(x,2,d$diffbind_libsize/mean(d$diffbind_libsize),"/")
  means <- data.frame(Conc_ctrl=log2(rowMeans(norm[,d$genotype=="ctrl"])+1e-9),
          Conc_mut=log2(rowMeans(norm[,d$genotype=="mut"])+1e-9),Conc=log2(rowMeans(norm)+1e-9))
  included <- rowSums(x)>0
  for (field in names(means)) {
    predicted <- means[[field]][included]
    issued <- regions[[field]][included]
    delta <- predicted-issued
    primary[[paste(name,field)]] <- data.frame(candidate=name,n_libs=nrow(d),column=field,n_windows=sum(included),
      pearson=cor(predicted,issued),median_diff=median(delta),mad_diff=median(abs(delta-median(delta))),
      frac_abs_diff_lt_0p1=mean(abs(delta)<.1))
  }
  fold <- means$Conc_mut[included]-means$Conc_ctrl[included]
  primary[[name]] <- data.frame(candidate=name,n_libs=nrow(d),column="Fold_vs_unshrunk_mut_minus_ctrl",
      n_windows=sum(included),pearson=cor(fold,regions$Fold[included]),
      median_diff=median(fold-regions$Fold[included]),mad_diff=NA_real_,frac_abs_diff_lt_0p1=NA_real_)

  # 2. The independent check scales MAPQ 30 read ends to the
  # average autosomal read count. Compare only regions with both
  # log2 concentrations above two and remove the median offset.
  good <- regions$Conc_ctrl>2 & regions$Conc_mut>2
  sample_depth <- depth$total[use]
  read_signal <- sweep(reads[,use],2,sample_depth,"/")*mean(sample_depth)
  measured <- list()
  for (gt in c("ctrl","mut")) {
    measured[[gt]] <- log2(rowMeans(read_signal[,d$genotype==gt])+1e-9)
    predicted <- measured[[gt]][good]
    issued <- regions[[paste0("Conc_",gt)]][good]
    delta <- predicted-issued
    centered <- abs(delta-median(delta))
    independent[[paste(name,gt)]] <- data.frame(candidate=alternative[i],genotype=gt,n_windows=sum(good),
               pearson=cor(predicted,issued),median_offset=median(delta),mad_after_offset=median(centered),
               frac_within_0p1=mean(centered<.1))
  }
  predictions[[name]] <- list(libraries=d$track,pairs=means,reads=measured,included=included,good=good)
}
results <- do.call(rbind,primary)
print(results,row.names=FALSE)
print(do.call(rbind,independent),row.names=FALSE)
difference <- regions$Conc_mut-regions$Conc_ctrl
report <- data.frame(up=sum(regions$FDR<threshold & regions$Fold>0),down=sum(regions$FDR<threshold & regions$Fold<0),
   pearson=cor(difference,regions$Fold),median=median(difference-regions$Fold))
print(report)
write_precise(results,file.path(scale_tables,"diffbind_provenance.tsv"))
write_precise(do.call(rbind,independent),file.path(scale_tables,"read_provenance.tsv"))
write_precise(report,file.path(scale_tables,"lab_fold_direction.tsv"))
saveRDS(predictions,file.path(scale_tables,"concentration_predictions.rds"))
cat("Saved all four adult sample hypotheses and both count rules in",scale_tables,"\n")
