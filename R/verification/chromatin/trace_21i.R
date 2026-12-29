# Rscript verification/chromatin/trace_21i.R from research/R
# Isolate the observed difference at 400 kb using two single-precision
# logarithms. The complete model and chromosome holdouts remain in R.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/oriented_effects.R")
source("21_variant/arm_balance.R")
source("21_variant/grid_windows.R")
source("21_variant/grid_models.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
out <- "21_variant/tables"
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
archive <- fread("../investigations/asymmetry/results/grid_prediction.tsv.gz")
reference <- archive[chip=="A" & dna=="B" & arm_kb==400 & model=="regional" & target=="sum" & mark=="ub"]
input <- read_grid(arm_dir,400L)
eligible <- input[share_ok==1 & pc_complete==1]
np <- reticulate::import("numpy",convert=FALSE)
log_native <- function(x) single_precision(log2(x))
log_archived <- function(x) as.numeric(reticulate::py_to_r(np$log2(np$asarray(x,dtype="float32"))))
details <- rbindlist(lapply(c("ncg_L","ncg_R","nref_L","nref_R"),function(label) {
  values <- eligible[[label]]
  a <- log_native(values)
  b <- log_archived(values)
  data.table(chrom=eligible$chrom,start=eligible$start,field=label,count=values,
             r_log2=a,source_log2=b,difference=a-b)
}))
print(details[,.(n=.N,changed=sum(difference!=0),largest=max(abs(difference))),by=field])
fwrite(details[difference!=0],"verification/chromatin/21i_float32_log.tsv",sep="\t")
predict_term <- function() {
  input <- grid_design(eligible,"A","B",extra=regional_terms,adjust=TRUE)
  prediction <- chromosome_predictions(input)
  summarize_predictions(prediction,nrow(eligible),draws)[target=="sum" & mark=="ub"]
}
comparison <- list()
for (type in c("native","archived")) {
  single_log2 <- if (type == "native") log_native else log_archived
  effect <- predict_term()
  comparison[[type]] <- data.table(method=type,full=effect$full,expected=reference$full,
                                   difference=effect$full-reference$full)
}
comparison <- rbindlist(comparison)
print(comparison)
fwrite(comparison,"verification/chromatin/21i_math_comparison.tsv",sep="\t")
