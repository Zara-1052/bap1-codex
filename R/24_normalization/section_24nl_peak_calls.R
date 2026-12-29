# 24_normalization/section_24nl_peak_calls.R
# Which peak calls change solely because a different library scale is used?
# Unit is a fixed autosomal full peak under an edgeR quasi-likelihood test.
# Inputs are 24na peaks, 24nc counts and 24nj normalization factors.
# Outputs include tables/peak_calls_*.tsv, an offset sweep and the
# peak-level data, models and calls under tables/fits/<mark>/.
# Working directory is research/R
# Rscript 24_normalization/section_24nl_peak_calls.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/peak_models.R")
root <- peak_result_dir("24_normalization","tables")
scales <- fread(file.path(root,"library_scales.tsv"),colClasses=list(character="unit"),na.strings="NA")
windows <- readRDS(file.path(root,"peaks.rds"))
focus <- Sys.getenv("BAP1_NORM_MARK")
assays <- if (nzchar(focus)) intersect(marks,focus) else marks
stopifnot(length(assays)>0L)
cat("edgeR",as.character(packageVersion("edgeR")),"\n")

# 24nl.1  Identify the testing population and the contrast ----
# The unpaired model compares all mutants to controls. Adding a
# date term estimates a genotype difference holding collection fixed.
# The last coefficient in either matrix is mutant minus control.
for (assay in assays) {
  folder <- file.path(root,"fits",assay)
  dir.create(folder,showWarnings=FALSE,recursive=TRUE)
  lib <- scales[system=="adult" & mark==assay]
  peaks <- copy(windows[[paste0("adult_",assay)]])
  counts <- readRDS(matrix_file(root,"adult",assay,"main"))$peaks
  cohort <- peak_population(counts,lib)
  peaks[,included:=cohort$kept]
  write_precise(peaks,file.path(folder,"population.tsv.gz"))
  saveRDS(cohort,file.path(folder,"cohort.rds"))
  cat(assay,sum(cohort$kept),"tested of",nrow(peaks),"autosomal peaks\n")
  print(cohort$unit_genotype)
  print(head(peaks[included==FALSE]))

  # 24nl.2  Inspect the depth model before changing the scale ----
  # Each fit re-estimates dispersion. BH adjustment is within this
  # one fitted assay and design, over every peak surviving the filter.
  depth <- fit_peaks(cohort,lib$M1_depth,"genotype")
  print(head(cbind(peaks[included==TRUE],depth$tested)))
  results <- list()
  for (method in peak_methods) {
    factors <- lib[[method]]
    if (anyNA(factors)) {
      cat(method,"has no complete scale for",assay,"\n")
      next
    }
    for (design in c("genotype","unit_genotype")) {
      key <- paste(method,design,sep="__")
      model <- if (method=="M1_depth" && design=="genotype") depth else fit_peaks(cohort,factors,design)
      saveRDS(model,file.path(folder,paste0(key,".rds")))
      results[[key]] <- cbind(data.table(system="adult",mark=assay,method=method,design=design),
                              summarize_calls(model$tested))
      cat(assay,key,results[[key]]$up,"up,",results[[key]]$down,"down\n")
    }
  }
  write_precise(rbindlist(results),file.path(root,paste0("peak_calls_",assay,".tsv")))

  # 24nl.3  Separate a constant genotype offset from library-specific scaling ----
  # The same hypothetical multiplier is applied to each mutant.
  sweep <- list()
  for (shift in seq(-1,1,by=.2)) {
    factors <- ifelse(lib$genotype=="mut",shift,0)
    model <- if (shift==0) depth else fit_peaks(cohort,factors,"genotype")
    key <- sprintf("shift_%+.1f",shift)
    saveRDS(model,file.path(folder,paste0(key,".rds")))
    sweep[[key]] <- cbind(data.table(system="adult",mark=assay,S=shift),
                         summarize_calls(model$tested)[,!"median_logFC"])
    cat(assay,key,sweep[[key]]$up,"up,",sweep[[key]]$down,"down\n")
  }
  write_precise(rbindlist(sweep),file.path(root,paste0("peak_calls_offset_sweep_",assay,".tsv")))

  # 24nl.4  Propagate the 24nf date and precision corrections ----
  # Rerun the affected model only. Rescoring a peak does not change
  # its location or the members of the multiple-testing family.
  corrections <- list()
  for (variant in c("rounding","registered","combined")) {
    corrected <- fread(file.path(root,paste0("library_scales_",variant,".tsv")),na.strings="NA")
    new <- corrected$M2a_lab_tracks[match(lib$name,corrected$name)]
    for (design in c("genotype","unit_genotype")) {
      old <- readRDS(file.path(folder,paste0("M2a_lab_tracks__",design,".rds")))
      revised <- if (all(new==old$scale)) old else fit_peaks(cohort,new,design)
      key <- paste(variant,design,sep="__")
      saveRDS(revised,file.path(folder,paste0(key,".rds")))
      difference <- revised$tested$logFC-old$tested$logFC
      corrections[[key]] <- cbind(data.table(mark=assay,version=variant,design=design,
                  calls_changed=sum(revised$tested$call!=old$tested$call),
                  signs_changed=sum(sign(revised$tested$logFC)!=sign(old$tested$logFC)),
                  max_change=max(abs(difference))),summarize_calls(revised$tested))
      cat(assay,key,corrections[[key]]$calls_changed,"changed classifications\n")
    }
  }
  write_precise(rbindlist(corrections),file.path(folder,"corrections.tsv"))
}
cat("Saved peak models in",file.path(root,"fits"),"\n")

