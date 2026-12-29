# 23_peak_coordinates/section_23co09b_other_scales.R
# Would the broader, unreported set of peak tests have responded differently?
# Unit    one eligible peak under one additional normalization and design
# Inputs  both 24ny extensions, with 24nl for the overlapping published subset
# Outputs additional peak decisions and the unchanged ESC comparisons kept separate from the historical report
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co09b_other_scales.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "24_normalization"
original <- file.path(study,"tables")
revised <- file.path(out,study)
source("23_peak_coordinates/peak_decisions.R")
support <- fread(file.path(summary_dir,"normalization_peak_support.tsv.gz"))
old <- readRDS(file.path(original,"peaks.rds"))
new <- readRDS(file.path(revised,"peaks.rds"))
panels <- c("adult_H2AK119ub","adult_H3K27ac","adult_H3K27me3","esc_H2AK119ub","esc_H3K27me3")

# 23co09b.1  Separate the extension from the published comparison ----
# The first joint analysis stopped before any of these results were
# reported. Apply the broader set of available normalizations as in
# 24ny. The original eleven adult methods were already handled in 09.
extra <- list()
for (panel in panels) {
  file <- file.path("extension",paste0(panel,".tsv"))
  a <- fread(file.path(original,file))
  b <- fread(file.path(revised,file))
  models <- paired_rows(a,b,c("system","mark","method","design","in_reported_comparison"))
  selected <- models$as_read[in_reported_comparison==FALSE]
  print(selected[,.(panel,additional=.N,minimum_calls=min(up+down)),by=design])
  assay <- unique(selected$mark)
  cohort <- file.path("extension",panel,"population.rds")
  old_eligible <- readRDS(file.path(original,cohort))$kept
  new_eligible <- readRDS(file.path(revised,cohort))$kept
  if (startsWith(panel,"adult")) {
    sites <- test_population(old[[panel]],new[[panel]],old_eligible,new_eligible,assay,support)
  } else {
    # The ESC union of control and KO intervals uses its own geometry.
    # Here the first base is one-based only for the shared display key.
    stopifnot(identical(old[[panel]],new[[panel]]),identical(old_eligible,new_eligible))
    sites <- old[[panel]][,.(chrom,workbook_start=start+1L,bed_start=start,end,label,extra_midpoints=0L,
                             kept_before=old_eligible,kept_after=new_eligible)]
  }

  # 23co09b.2  Check eligibility, sign and BH threshold for each test ----
  for (j in seq_len(nrow(selected))) {
    kind <- selected$system[j]
    rule <- selected$method[j]
    formula <- selected$design[j]
    id <- paste(rule,formula,sep="__")
    fit <- file.path("extension",panel,paste0(id,".rds"))
    extra[[paste(panel,id)]] <- compare_ql(sites,file.path(original,fit),file.path(revised,fit),
                              assay,paste0("extension_",kind),rule,formula)
  }
}
tallies <- rbindlist(lapply(extra,"[[","summary"))
changes <- rbindlist(lapply(extra,"[[","changes"))
print(tallies[,.(models=.N,tests=sum(tested),sign=sum(sign_changes),
   calls=sum(changed),largest=max(max_abs_log2)),by=.(analysis,mark)])
write_precise(tallies,file.path(summary_dir,"normalization_extension_models.tsv"))
write_precise(changes,file.path(summary_dir,"normalization_extension_decisions.tsv.gz"))
cat("Saved additional models and threshold crossings in",summary_dir,"\n")
