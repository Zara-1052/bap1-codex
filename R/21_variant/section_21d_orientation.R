# 21_variant/section_21d_orientation.R
# Does the arm with the larger chromatin shift also change more in 5mCG or 5hmCG?
# Unit: one eligible center with two equally wide arms. Inference separately
# uses matched pool strata and chromosome resampling.
# Inputs: responses from 21c and split identities from 21a.
# Outputs: tables/{panel.tsv,oriented.tsv.gz}, membership example, draws and
# the same estimates under tables/historical for the number-only assignment.
# Working directory: research/R
# Rscript 21_variant/section_21d_orientation.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/oriented_effects.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR", file.path(Sys.getenv("TMPDIR", tempdir()), "bap1_arms"))
out <- "21_variant/tables"
draws <- chromosome_draws()
fwrite(as.data.table(draws),file.path(out,"chromosome_draws.tsv.gz"),sep="\t")

# 21d.1  Inspect H2AK119ub at 2–5 kb before extending to other scales ----
# Select the fifth of strongest absolute differences in split A. A positive
# score means the right side gained more or lost less. Split B tests that
# direction without selecting the same data twice.
example <- read_effects(arm_dir,"lineage",3L,columns = c("ub_A","ub_B","mc","hmc","sum"))
boundary <- quantile(abs(example$ub_A), .8, type = 7L)
example[, selected := abs(ub_A) >= boundary & abs(ub_A) > 0]
example[, direction := sign(ub_A)]
example[, held := direction * ub_B]
example[, mc_points := direction * mc]
example[, hmc_points := direction * hmc]
print(example[, .(n = .N, held_log2 = mean(held), mc_points = mean(mc_points),
                  hmc_points = mean(hmc_points)), by = selected])
print(head(example[selected == TRUE]))
fwrite(example, file.path(out,"ub_2_to_5_kb_orientation.tsv.gz"), sep = "\t")

# 21d.2  Check measurement agreement and alternative selection rules ----
# A trial using all sites, standard signal thresholds and a disjoint subset
# helps separate the effect of strong selection from the effect of overlap.
# For the historical comparison change only the two modified H2A.Z assignments.
for (historical in c(FALSE,TRUE)) {
  destination <- if (historical) file.path(out,"historical") else out
  agreement <- oriented <- list()
  for (panel in c("lineage","atac","ub")) {
    for (b in distance_bands$band) {
      d <- read_effects(arm_dir, panel, b, historical)
      group <- paste(panel,b,sep="_")
      agreement[[group]] <- split_agreement(d,panel,b)
      populations <- list(all = rep(TRUE,nrow(d)))
      if (panel == "lineage") {
        populations$disjoint <- separate_centers(d$center,d$chrom,b)
        populations$CG5 <- d$ncg_L >= 5L & d$ncg_R >= 5L
        populations$high_signal <- d$atac_min >= 1 & d$ac_min >= 1 & d$ub_min >= .5
        populations$symmetric_P12 <- abs(d$e_sum_ctrl) <= 10 & abs(d$e_hmc_ctrl) <= 5
      }
      for (name in names(populations)) {
        rows <- which(populations[[name]])
        if (length(rows) < 500L) {
          cat("Omitted",group,name,length(rows),"sites\n")
          next
        }
        oriented[[paste(group,name)]] <- orientation_panel(d[rows],panel,b,name,draws)
      }
      cat(format(Sys.time()),panel,b,nrow(d),"eligible centers\n")
      rm(d)
      gc()
    }
  }
  scores <- rbindlist(agreement)
  exposures <- rbindlist(oriented,fill=TRUE)
  fwrite(scores,file.path(destination,"panel.tsv"),sep="\t")
  fwrite(exposures,file.path(destination,"oriented.tsv.gz"),sep="\t",na="NA")
  cat("Saved", nrow(exposures), "oriented estimates to", destination, "\n")
}

# 21d.3  Quantify the change in independent-run agreement ----
current <- fread(file.path(out,"panel.tsv"))
earlier <- fread(file.path(out,"historical/panel.tsv"))
partition_change <- merge(current[, .(reference,band,assay,n,run = split_r)],
                          earlier[, .(reference,band,assay,n,number = split_r)],
                          by = c("reference","band","assay","n"))
partition_change[, delta_r := run - number]
print(partition_change[reference == "lineage" & assay %in% c("zac","zub")])
fwrite(partition_change,file.path(out,"agreement_changes.tsv"),sep="\t")
