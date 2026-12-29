# 23_peak_coordinates/section_23co09_peak_decisions.R
# Which individual peaks change edgeR call after restoring their first base?
# Unit    one filtered peak within one mark, normalization and design
# Inputs  23co07 counts, 24nl initial models, 24nw exact models and 24no readable-only fits
# Outputs membership and both call and direction changes at BH FDR 0.05, including unaltered counts
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co09_peak_decisions.R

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
marks <- c("H2AK119ub","H3K27ac","H3K27me3")

# 23co09.1  Trace the depth-only H2AK119ub fit first ----
# All retained midpoints contribute, including those outside the
# readable mask. The site filter precedes normalization. The reported
# model uses mutant minus control. A date term is a distinct refit.
population <- function(assay) {
  name <- file.path("fits",assay,"population.tsv.gz")
  a <- fread(file.path(original,name))
  b <- fread(file.path(revised,name))
  test_population(a,b,a$included,b$included,assay,support)
}
ub <- population("H2AK119ub")
file <- "fits/H2AK119ub/M1_depth__genotype.rds"
depth <- compare_ql(ub,file.path(original,file),file.path(revised,file),
                    "H2AK119ub","initial","M1_depth","genotype")
print(depth$summary)
print(depth$changes[changed_label==TRUE])

# 23co09.2  Keep the registration and eligibility corrections distinct ----
# The 24nw model lists point to a shared underlying fit when the
# correction to eligibility had no effect on a particular scale.
# Keep the changed library assignment separate from the peak start.
main <- sensitivity <- eligibility <- list()
for (assay in marks) {
  sites <- population(assay)
  eligibility[[assay]] <- sites
  path <- file.path("fits",assay)
  methods <- fread(file.path(original,paste0("peak_calls_",assay,".tsv")))
  corrected <- file.path("exact",paste0(assay,"_model_changes.tsv"))
  old_map <- fread(file.path(original,corrected))
  new_map <- fread(file.path(revised,corrected))
  for (i in seq_len(nrow(methods))) {
    rule <- methods$method[i]
    formula <- methods$design[i]
    id <- paste(rule,formula,sep="__")
    fit <- file.path(path,paste0(id,".rds"))
    key <- paste(assay,id)
    main[[key]] <- compare_ql(sites,file.path(original,fit),file.path(revised,fit),
                              assay,"initial",rule,formula)
    left <- old_map[method==rule & design==formula,model]
    right <- new_map[method==rule & design==formula,model]
    stopifnot(length(left)==1L,length(right)==1L)
    main[[paste("exact",key)]] <- compare_ql(sites,left,right,assay,"exact",rule,formula)
  }

  # 23co09.3  Compare the constant offsets and isolated plotting fixes ----
  for (shift in seq(-1,1,by=.2)) {
    rule <- sprintf("shift_%+.1f",shift)
    fit <- file.path(path,paste0(rule,".rds"))
    sensitivity[[paste(assay,rule)]] <- compare_ql(sites,file.path(original,fit),file.path(revised,fit),
                                                  assay,"offset",rule,"genotype")
  }
  for (version in c("rounding","registered","combined")) {
    for (formula in c("genotype","unit_genotype")) {
      fit <- file.path(path,paste0(version,"__",formula,".rds"))
      sensitivity[[paste(assay,version,formula)]] <- compare_ql(sites,file.path(original,fit),
                              file.path(revised,fit),assay,"plot_correction",version,formula)
    }
  }
}

# 23co09.4  Revisit the independent readable-midpoint model ----
# Here chromosomes are sorted as text. Match physical intervals back
# to 23co07 before interpreting a changed count, sign or threshold.
alternate <- secondary <- list()
for (assay in marks) {
  path <- file.path("independent","fits")
  design_file <- file.path(path,paste0(assay,"_design.rds"))
  a <- readRDS(file.path(original,design_file))
  b <- readRDS(file.path(revised,design_file))
  sites <- test_population(a$panel,b$panel,a$filter,b$filter,assay,support,readable=TRUE)
  secondary[[assay]] <- sites
  rules <- names(a$scales)
  if (assay=="H3K27me3") rules <- c(rules,"lab_tracks_registered","lab_tracks_plus5_registered")
  for (rule in rules) {
    fit <- file.path(path,paste0(assay,"_",rule,".rds"))
    alternate[[paste(assay,rule)]] <- compare_ql(sites,file.path(original,fit),
                       file.path(revised,fit),assay,"readable",rule,"genotype")
  }
}

# 23co09.5  Separate an altered count from a shared change in the fit ----
# Re-estimation of dispersion and the BH adjustment can alter a call
# even at a peak with no new midpoint. Keep each model as a separate
# sensitivity. The same locus may appear in many of them.
tested <- rbindlist(list(all_midpoints=rbindlist(eligibility,idcol="mark"),
                     readable=rbindlist(secondary,idcol="mark")),idcol="rule")
fits <- c(main,sensitivity,alternate)
tallies <- rbindlist(lapply(fits,"[[","summary"))
changed <- rbindlist(lapply(fits,"[[","changes"))
print(tallies[analysis=="exact",.(models=.N,min_changes=min(changed),max_changes=max(changed),
                            largest_log2=max(max_abs_log2)),by=.(mark,design)])
print(changed[analysis=="exact" & changed_label==TRUE,
              .(loci=uniqueN(.SD,by=c("chrom","workbook_start","end")),
                among_unchanged_counts=sum(extra_midpoints==0)),by=mark])
write_precise(tested,file.path(summary_dir,"normalization_test_population.tsv.gz"))
write_precise(tallies,file.path(summary_dir,"normalization_peak_models.tsv"))
write_precise(changed,file.path(summary_dir,"normalization_peak_decisions.tsv.gz"))
cat("Saved",nrow(tallies),"fitted comparisons and",nrow(changed),"decision rows in",summary_dir,"\n")
