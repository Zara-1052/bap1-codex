# 24_normalization/section_24nw_exact_peak_calls.R
# Which peaks change category when boundary and registration errors are repaired?
# Unit is one fixed peak in a genotype or date-adjusted QL comparison.
# Inputs are 24nl fits, 24nv factors and 24na peak identities.
# Outputs include tables/exact/peak_calls_*.tsv, *_changes.tsv.gz and the
# new peak-level estimates in tables/exact/fits/<mark>/.
# Working directory is research/R
# Rscript 24_normalization/section_24nw_exact_peak_calls.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/peak_models.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"exact")
scales <- fread(file.path(out,"library_scales.tsv"),colClasses=list(character="unit"),na.strings="NA")
focus <- Sys.getenv("BAP1_NORM_MARK")
assays <- if (nzchar(focus)) intersect(marks,focus) else marks

# 24nw.1  Keep the original filter and test family fixed ----
# Registration and rounding corrections have already been fitted
# separately in 24nl. Reuse these only after checking the exact factors.
for (assay in assays) {
  before <- file.path(root,"fits",assay)
  folder <- file.path(out,"fits",assay)
  dir.create(folder,showWarnings=FALSE,recursive=TRUE)
  cohort <- readRDS(file.path(before,"cohort.rds"))
  panel <- fread(file.path(before,"population.tsv.gz"))[included==TRUE]
  corrected <- scales[system=="adult" & mark==assay]
  stopifnot(identical(cohort$units$name,corrected$name),nrow(panel)==nrow(cohort$counts))
  results <- changes <- where <- list()
  for (method in peak_methods) {
    a <- corrected[[method]]
    for (design in c("genotype","unit_genotype")) {
      key <- paste(method,design,sep="__")
      raw <- file.path(before,paste0(key,".rds"))
      old <- readRDS(raw)
      if (method=="M2a_lab_tracks") raw <- file.path(before,paste0("combined__",design,".rds"))
      previous <- readRDS(raw)
      fit <- if (all(a==previous$scale)) previous else fit_peaks(cohort,a,design)
      if (any(a!=previous$scale)) {
        raw <- file.path(folder,paste0(key,".rds"))
        saveRDS(fit,raw)
      }
      results[[key]] <- cbind(data.table(system="adult",mark=assay,method=method,design=design),
                              summarize_calls(fit$tested))
      changes[[key]] <- data.table(mark=assay,method=method,design=design,
               size_change=max(abs(fit$scale-old$scale)),max_logFC=max(abs(fit$tested$logFC-old$tested$logFC)),
               signs=sum(sign(fit$tested$logFC)!=sign(old$tested$logFC)),
               calls=sum(fit$tested$call!=old$tested$call),model=raw)
      moved <- which(fit$tested$call!=old$tested$call | sign(fit$tested$logFC)!=sign(old$tested$logFC))
      if (length(moved)) {
        where[[key]] <- cbind(panel[moved,.(chrom,start,end,label)],data.table(mark=assay,method=method,
           design=design,before=old$tested$call[moved],after=fit$tested$call[moved],
           initial_FDR=old$tested$FDR[moved],final_FDR=fit$tested$FDR[moved],
           initial_logFC=old$tested$logFC[moved],final_logFC=fit$tested$logFC[moved]))
      }
      cat(assay,key,changes[[key]]$calls,"call changes\n")
    }
  }
  write_precise(rbindlist(results),file.path(out,paste0("peak_calls_",assay,".tsv")))
  write_precise(rbindlist(changes),file.path(out,paste0(assay,"_model_changes.tsv")))
  write_precise(rbindlist(where),file.path(out,paste0(assay,"_peak_changes.tsv.gz")))
}
cat("Saved corrected testing families in",out,"\n")

