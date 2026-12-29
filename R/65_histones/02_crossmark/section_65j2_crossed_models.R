# 65_histones/02_crossmark/section_65j2_crossed_models.R
# Are gains in the opposite mark robust to model, scale and collection date?
# Unit    One tested autosomal peak within a mark and control peak set.
# Inputs  Ordered count matrices, sample designs, scales and lab rows from 65j.
# Outputs 65_histones/02_crossmark/tables/models/<coordinate>_<quality>/
#         <analysis>/factorial.rds, factorial.tsv.
# From research/R in R_env run
# Rscript 65_histones/02_crossmark/section_65j2_crossed_models.R

source("65_histones/02_crossmark/mark_models.R")
set.seed(1)
folder <- "65_histones/02_crossmark/tables"
panels <- read.delim(file.path(folder,"panels.tsv"))
# Run one matrix family at a time by setting HISTONE_COUNTS to
# lab_q15, lab_q0, bed_q15 or bed_q0. A plain invocation runs all four.
families <- c("lab_q15","lab_q0","bed_q15","bed_q0")
chosen <- Sys.getenv("HISTONE_COUNTS","all")
if (chosen!="all") families <- match.arg(chosen,families)

# 1. Inspect one assay. The mutant coefficient is relative to control.
# With a date effect, the genotype contrast is estimated within dates.
# These eight alternatives were planned before the audit recount.
first <- file.path(folder,"models",families[1],panels$analysis[1])
four_c <- readRDS(file.path(first,"input.rds"))
print(head(four_c$y))
print(with(four_c$design,table(date,genotype)))
depth <- wald_result(four_c,"full",~genotype)
print(head(cbind(four_c$lab["peak_id"],depth$values)))
print(summarize_panel(four_c,depth,"D_full_g"))

# 2. Hold sites fixed while changing one assumption at a time.
# ATAC has no homologous histone anchor and receives seven fits.
factorial_models <- function(x,baseline=NULL) {
  if (is.null(baseline)) baseline <- wald_result(x,"full",~genotype)
  tests <- list(
    D_full_g=baseline,
    D_full_dg=wald_result(x,"full",~date+genotype),
    E_full_g=ql_result(x,"full",~genotype),
    E_full_dg=ql_result(x,"full",~date+genotype),
    E_tmm_g=ql_result(x,"tmm",~genotype),
    E_tmm_dg=ql_result(x,"tmm",~date+genotype),
    E_bg_dg=ql_result(x,"bg",~date+genotype))
  if (x$panel$mark!="ATAC") tests$E_anchor_dg <- ql_result(x,"anchor",~date+genotype)
  tests
}

# 3. Compare all six panels. Store raw tests in the original site
# order so that a single Fold, FDR and nearby BED edge can be traced.
# Set HISTONE_PANELS to comma-separated panel names to focus a rerun.
active <- strsplit(Sys.getenv("HISTONE_PANELS",paste(panels$analysis,collapse=",")),",")[[1]]
stopifnot(length(active)>0L,all(active %in% panels$analysis))
for (family in families) {
  for (name in active) {
    path <- file.path(folder,"models",family,name)
    x <- readRDS(file.path(path,"input.rds"))
    baseline <- if (path==first) depth else NULL
    tests <- factorial_models(x,baseline)
    report <- do.call(rbind,lapply(names(tests),function(arm) summarize_panel(x,tests[[arm]],arm)))
    print(report[c("analysis","arm","up","down","median_logFC","norm_offset_vs_full")])
    saveRDS(tests,file.path(path,"factorial.rds"))
    write_precise(report,file.path(path,"factorial.tsv"))
    cat(format(Sys.time()),"saved",length(tests),"contrasts in",path,"\n")
  }
}
print(sessionInfo())
