# 24_normalization/section_24ny_unfinished_comparison.R
# Historical extension. The first broad fit was stopped before it
# exported a table. Which calls would the remaining scales imply?
# Unit is an eligible adult consensus peak or ESC union peak.
# Inputs are the original 24nj factors, 24nc counts and completed 24nl fits.
# Outputs in tables/extension/ stay separate from the reported results.
# Working directory is research/R
# Rscript 24_normalization/section_24ny_unfinished_comparison.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/peak_models.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"extension")
dir.create(out,showWarnings=FALSE)
scales <- fread(file.path(root,"library_scales.tsv"),na.strings="NA",colClasses=list(character="unit"))
available <- grep("^M",names(scales),value=TRUE)
groups <- unique(scales[,.(system,mark)])
focus <- Sys.getenv("BAP1_NORM_PANEL")
if (nzchar(focus)) groups <- groups[paste(system,mark,sep="_")==focus]
stopifnot(nrow(groups)>0L)

# 24ny.1  Apply the preserved 24nl setup to the originally named scope ----
# Only two filter totals and a stopping log survive for this first
# attempt. Use the two designs from its replacement. These fits describe
# an extension and do not establish that the first run reached them.
for (i in seq_len(nrow(groups))) {
  kind <- groups$system[i]
  assay <- groups$mark[i]
  id <- paste(kind,assay,sep="_")
  lib <- scales[system==kind & mark==assay]
  counts <- readRDS(matrix_file(root,kind,assay,"main"))$peaks
  cohort <- peak_population(counts,lib)
  folder <- file.path(out,id)
  dir.create(folder,showWarnings=FALSE)
  saveRDS(cohort,file.path(folder,"population.rds"))
  cat(id,sum(cohort$kept),"tested of",length(cohort$kept),"peaks\n")
  estimates <- list()
  for (method in available) {
    a <- lib[[method]]
    if (anyNA(a)) next
    for (design in c("genotype","unit_genotype")) {
      name <- paste0(method,"__",design,".rds")
      in_final <- kind=="adult" && method %in% peak_methods
      if (in_final) {
        fit <- readRDS(file.path(root,"fits",assay,name))
        stopifnot(all(fit$scale==a),nrow(fit$tested)==sum(cohort$kept))
      } else {
        fit <- fit_peaks(cohort,a,design)
        saveRDS(fit,file.path(folder,name))
      }
      estimates[[name]] <- cbind(data.table(system=kind,mark=assay,method=method,
             design=design,in_reported_comparison=in_final),summarize_calls(fit$tested))
      cat(id,method,design,estimates[[name]]$up,"up,",estimates[[name]]$down,"down\n")
    }
  }
  result <- rbindlist(estimates)
  write_precise(result,file.path(out,paste0(id,".tsv")))
  print(result[,.(n=.N,min_up=min(up),max_up=max(up),min_down=min(down),max_down=max(down)),
        by=.(design,in_reported_comparison)])
}
cat("Saved the separately labeled extension in",out,"\n")

