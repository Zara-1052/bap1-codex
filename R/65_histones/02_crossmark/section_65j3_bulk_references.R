# 65_histones/02_crossmark/section_65j3_bulk_references.R
# Can the depth-scale increase also be seen outside either type of peak?
# Unit    One tested peak under each alternative denominator and design.
# Inputs  65j Q15 library sizes, quiet midpoints, genome TMM and counts.
# Outputs 65_histones/02_crossmark/tables/models/{lab,bed}_q15/
#         <analysis>/bulk.rds and bulk.tsv.
# From research/R in R_env run
# Rscript 65_histones/02_crossmark/section_65j3_bulk_references.R

source("65_histones/02_crossmark/mark_models.R")
folder <- "65_histones/02_crossmark/tables"
panels <- read.delim(file.path(folder,"panels.tsv"))
coordinates <- c("lab","bed")
chosen <- Sys.getenv("HISTONE_EDGE","all")
if (chosen!="all") coordinates <- match.arg(chosen,coordinates)

# 1. These comparisons were added after the first fit. A quiet
# reference assumes that chromatin far from both peak sets carries
# the same amount per nucleus in both genotypes. We cannot measure
# that absolute amount here. Fit the date term and its omission.
bulk_models <- function(x) {
  quiet <- list(
    E_quiet_g=ql_result(x,"quiet",~genotype),
    E_quiet_dg=ql_result(x,"quiet",~date+genotype),
    E_quiet_bed_g=ql_result(x,"quiet_bed",~genotype),
    E_quiet_bed_dg=ql_result(x,"quiet_bed",~date+genotype))
  # Repeating DESeq2 on the depth, quiet and genome references
  # separates the denominator change from the change of estimator.
  if (startsWith(x$panel$claim,"control")) return(quiet)
  alternatives <- list(
    D_full_g=wald_result(x,"full",~genotype),
    D_full_dg=wald_result(x,"full",~date+genotype),
    D_quiet_g=wald_result(x,"quiet",~genotype),
    D_quiet_dg=wald_result(x,"quiet",~date+genotype),
    D_bg_g=wald_result(x,"bg",~genotype),
    D_bg_dg=wald_result(x,"bg",~date+genotype),
    D_quiet_bed_g=wald_result(x,"quiet_bed",~genotype),
    D_quiet_bed_dg=wald_result(x,"quiet_bed",~date+genotype))
  c(quiet,alternatives)
}

# 2. Keep the 15 kb bin-edge correction independent of the one-base
# change to peak counting. The lab and BED variants each get both.
# Set HISTONE_PANELS to comma-separated panel names to focus a rerun.
active <- strsplit(Sys.getenv("HISTONE_PANELS",paste(panels$analysis,collapse=",")),",")[[1]]
stopifnot(length(active)>0L,all(active %in% panels$analysis))
for (coord in coordinates) {
  for (name in active) {
    path <- file.path(folder,"models",paste0(coord,"_q15"),name)
    x <- readRDS(file.path(path,"input.rds"))
    tests <- bulk_models(x)
    report <- do.call(rbind,lapply(names(tests),function(arm) summarize_panel(x,tests[[arm]],arm)))
    print(report[c("analysis","arm","up","down","median_logFC","norm_offset_vs_full")])
    saveRDS(tests,file.path(path,"bulk.rds"))
    write_precise(report,file.path(path,"bulk.tsv"))
    cat(format(Sys.time()),"saved",length(tests),"contrasts in",path,"\n")
  }
}
print(sessionInfo())
