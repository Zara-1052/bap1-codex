# 25_ring1b/section_25z2_earlier_fits.R
# Why were three early attempts to recover the RING1B model superseded?
# Unit    One consensus interval and one DESeq2 contrast.
# Inputs  25w1 and 25w2. Historical replay only.
# Outputs 25_ring1b/tables/models/historical/ early fits and calibration.
# From research/R in diffbind run
# Rscript 25_ring1b/section_25z2_earlier_fits.R

source("25_ring1b/peak_models.R")
out <- "25_ring1b/tables"
models <- file.path(out,"models/historical")
dir.create(models,recursive=TRUE,showWarnings=FALSE)
measurement <- readRDS(file.path(out,"recount.rds"))
libraries <- fread(file.path(out,"libraries.tsv"))
workers <- as.integer(Sys.getenv("BAP1_RING_CORES","3"))
plans <- study_designs(libraries)

# 25z2.1  A normalized score is already scaled ----
# The first attempt mistook normalized binding scores for raw
# counts, removed their fractional parts and normalized them again.
# Retain this intentionally invalid matrix separately from the reads.
raw <- measurement$fragment$matrix
truncated <- measurement$normalized$matrix
storage.mode(truncated) <- "integer"
print(data.frame(library=colnames(raw),changed=colSums(raw!=truncated),
                 zeroed=colSums(raw>0L & truncated==0L),original_total=colSums(raw),
                 truncated_total=colSums(truncated)))

# 25z2.2  Why did the next extraction fail? ----
# An earlier field lookup assumed the same column names on both
# paths. Preserve the actual failure before using the positions in 25w2.
fit <- readRDS(file.path(out,"primary.rds"))
p <- fit$primary$peaks[[1]]
wrong <- paste(p$Chr,p$Start,p$End)
error <- tryCatch(data.frame(peak=wrong,measurement$primary$matrix),error=conditionMessage)
stopifnot(is.character(error))
print(error)
writeLines(error,file.path(models,"missing_field.txt"))

# 25z2.3  The mean-dispersion trend changes the calls ----
# Hold fixed the actual read counts and normalization factors while
# replacing the parametric trend with the local trend of the lab fit.
plan <- plans[["3rep_labelled"]]
samples <- design_rows(libraries,plan$take)
normalization <- fit$normalization
calibration <- lapply(c("parametric","local"),function(trend)
  fit_regions(measurement$primary$matrix,measurement$primary$peak,samples,
              ~cond,NULL,normalization$lib.sizes,"arithmetic",trend))
stopifnot(max(abs(calibration[[1]]$sf-normalization$norm.factors))<1e-12)
print(rbindlist(lapply(calibration,function(x)data.table(trend=x$trend,gains=x$up,losses=x$down))))
saveRDS(calibration,file.path(models,"calibration.rds"))

# 25z2.4  Replay the two completed superseded series ----
# Both used geometric mean library scaling or peak-based factors.
# The third attempt fixed the count matrix but still fitted the
# default parametric trend. No pair group implies a verified deletion.
labels <- c("3rep_labelled","all8_labelled_prep","deleted_p3p4_paired","undeleted_p1p2_paired",
            "all8_group_del_vs_ctrl","all8_group_undel_vs_ctrl","all8_group_del_vs_undel")
settings <- rbind(CJ(design=labels,norm="lib",version=c("truncated","parametric")),
                  CJ(design=labels[c(1,3,4)],norm="rle",version=c("truncated","parametric")))
estimate <- function(setting) {
  plan <- plans[[setting$design]]
  rows <- design_rows(libraries,plan$take)
  matrix <- if (setting$version=="truncated") truncated else raw
  reference <- if (setting$norm=="lib") "geometric" else "rle"
  fit_regions(matrix[,plan$take],measurement$fragment$peak,rows,plan$formula,plan$contrast,
              measurement$depth$Reads[plan$take],reference,"parametric")
}
fits <- fit_settings(settings,estimate,workers)
print(fits$summary[design=="3rep_labelled"])
saveRDS(fits,file.path(models,"earlier.rds"))
write_precise(fits$summary,file.path(models,"earlier_calls.tsv"))
write_precise(combine_peaks(fits$models,settings),file.path(models,"earlier_effects.tsv.gz"))
cat("Saved superseded fits in",models,"\n")
