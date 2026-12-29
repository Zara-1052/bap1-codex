# 25_ring1b/section_25z1_relative_binding.R
# Does the direction balance of RING1B changes depend on the reference scale?
# Unit    One peak, a specified contrast and a choice of count and normalization.
# Inputs  25w2 fragment matrix on the primary three-pair consensus.
# Outputs 25_ring1b/tables/models/ refits.rds, refit_effects.tsv.gz and refit_calls.tsv.
# From research/R in diffbind run
# Rscript 25_ring1b/section_25z1_relative_binding.R

source("25_ring1b/peak_models.R")
out <- "25_ring1b/tables"
models <- file.path(out,"models")
dir.create(models,recursive=TRUE,showWarnings=FALSE)
measurement <- readRDS(file.path(out,"recount.rds"))
libraries <- fread(file.path(out,"libraries.tsv"))
workers <- as.integer(Sys.getenv("BAP1_RING_CORES","3"))
designs <- study_designs(libraries)
fragments <- measurement$fragment$matrix
depth <- measurement$depth$Reads
stopifnot(identical(libraries$id,colnames(fragments)),identical(libraries$id,measurement$depth$ID))

# 25z1.1  Use the recorded three mutant and three control labels first ----
# Compare mutant minus control at each full peak. This first fit uses
# the number of paired fragments in the entire library as the reference.
# The original local dispersion trend and BH family are held fixed.
primary <- designs[["3rep_labelled"]]
six <- design_rows(libraries,primary$take)
X <- model.matrix(~cond,six)
print(X)
six_depth <- depth[primary$take]
print(data.frame(sample=six$id,depth=six_depth,relative=six_depth/mean(six_depth)))
three_pairs <- fit_regions(fragments[,primary$take],measurement$fragment$peak,six,
                           ~cond,c("cond","mut","ctrl"),six_depth,"arithmetic")
print(three_pairs$value[1:3])
cat("Three-pair fragment calls",three_pairs$up,"gains and",three_pairs$down,"losses\n")

# 25z1.2  Change one measurement choice at a time ----
# RLE assumes a stable median over occupied peaks. Doubling every
# fragment emulates the total number of mates, without changing their
# locations. Neither choice identifies an absolute amount per nucleus.
# Record both mixed pairings as well as the original exploratory split.
estimate <- function(setting) {
  if (setting$design=="3rep_labelled" && setting$counts=="frag" && setting$norm=="lib")
    return(three_pairs)
  plan <- designs[[setting$design]]
  rows <- design_rows(libraries,plan$take)
  count <- fragments[,plan$take]
  if (setting$counts=="x2") count <- count*2L
  reference <- if (setting$norm=="lib") "arithmetic" else "rle"
  fit_regions(count,measurement$fragment$peak,rows,plan$formula,plan$contrast,
              depth[plan$take],reference)
}
settings <- CJ(design=names(designs),norm=c("lib","rle"),counts=c("frag","x2"),sorted=FALSE)
fits <- fit_settings(settings,estimate,workers)
all_peaks <- combine_peaks(fits$models,settings)
print(fits$summary[counts=="frag"])
saveRDS(fits,file.path(models,"refits.rds"))
write_precise(fits$summary,file.path(models,"refit_calls.tsv"))
write_precise(all_peaks,file.path(models,"refit_effects.tsv.gz"))
cat("Saved",nrow(all_peaks),"full-precision peak estimates in",models,"\n")
print(sessionInfo())
