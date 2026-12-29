# 21_variant/section_21c_contrasts.R
# Which arm changes more in the mutant before choosing a direction?
# Unit: a pair of equal-width windows around one center, with matched support.
# Inputs: measurements from 21b, both sets of splits from 21a, 01a pool key.
# Outputs: tables/dna_order.tsv, analysis rows in BAP1_ARM_DIR/effects.
# Working directory: research/R
# Rscript 21_variant/section_21c_contrasts.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
out <- "21_variant/tables"
arm_dir <- Sys.getenv("BAP1_ARM_DIR", file.path(Sys.getenv("TMPDIR", tempdir()), "bap1_arms"))
dir.create(file.path(arm_dir,"effects"), recursive = TRUE, showWarnings = FALSE)
pools <- readRDS("01_measurements/tables/library_qc.rds")
current <- fread(file.path(out,"splits.tsv"))
old <- fread(file.path(out,"historical/splits.tsv"))
early <- fread("../manifests/chromatin_tracks.tsv")[stage == "P12" & role == "primary" &
                                                   mark %in% c("ac","ub","me3")]
focus <- Sys.getenv("BAP1_ARM_CHROM")
chromosomes <- if (nzchar(focus)) strsplit(focus,",",fixed=TRUE)[[1L]] else chromosomes_mm10

# 21c.1  Keep pool order separate from the biological contrast ----
# The y0...y7 columns contain each pool's right-minus-left measurement.
# A and B denote DNA batches for the DNA columns, or separate chromatin
# preparations for the histone and accessibility columns.
dna_order <- as.data.table(pools)[, .(sample_id,stage,condition,batch,sex)]
dna_order[, column := paste0("y", seq_len(.N) - 1L), by = stage]
print(dna_order)
fwrite(dna_order, file.path(out,"dna_order.tsv"), sep = "\t")

# 21c.2  Hold both sides and methylation support fixed ----
for (chr in chromosomes) {
  cat(format(Sys.time()),chr,"matching left and right arms\n")
  all_arms <- as.data.table(read_parquet(file.path(arm_dir,paste0(chr,".parquet"))))
  key <- c("chrom","reference","center","id","band")
  l <- which(all_arms$side == "L")
  r <- which(all_arms$side == "R")
  stopifnot(identical(all_arms[l,..key], all_arms[r,..key]))
  supported <- all_arms$ncg[l] >= 3L & all_arms$ncg[r] >= 3L &
               all_arms$ns[l] + all_arms$ns[r] == 0
  left <- all_arms[l[supported]]
  right <- all_arms[r[supported]]
  cat(sum(!supported), "pairs failed CpG support or had an N base\n")
  rm(all_arms)

  # For a single example, subtract control 5mCG from mutant 5mCG on
  # each arm. Subtract the left shift from the right. A response shared by
  # both arms disappears. Pooled mice enter once through their pool's mean.
  example <- 1L
  mc <- paste0(pools$sample_id[pools$stage == "adult"], "_mc")
  left_change <- mean(as.numeric(left[example,mc[5:8],with=FALSE])) -
                 mean(as.numeric(left[example,mc[1:4],with=FALSE]))
  right_change <- mean(as.numeric(right[example,mc[5:8],with=FALSE])) -
                  mean(as.numeric(right[example,mc[1:4],with=FALSE]))
  cat("Center",left$center[example],"5mCG changes (points): left",left_change,
      "right",right_change,"difference",right_change - left_change,"\n")

  # For histone tracks the group mean is transformed as log2(mean + .25)
  # before subtraction. Keep both original recorded library partitions
  # and the corrected run partitions for the two affected H2A.Z marks.
  values <- arm_effects(left, right, pools, current, early, old)
  stopifnot(abs(values$mc[example] - (right_change - left_change)) < 1e-9)
  effects <- cbind(left[, ..key], as.data.table(lapply(values, single_precision)))
  stopifnot(all(vapply(effects[, !key, with=FALSE], function(x) all(is.finite(x)), logical(1))))
  cat(nrow(effects), "eligible pairs\n")
  for (panel in c("lineage","atac","ub")) {
    for (b in distance_bands$band) {
      frame <- effects[reference == panel & band == b]
      saveRDS(frame, arm_file(arm_dir,chr,panel,b), compress = "gzip")
    }
  }
  rm(left, right, values, effects)
  gc()
}
cat("Saved the anchored response tables in the effects subdirectory of BAP1_ARM_DIR\n")
