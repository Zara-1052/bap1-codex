# 43_specificity/section_43b_starting_context.R
# Which starting conditions might accompany ATAC gain or loss?
# Unit: one selected adult summit with assays summarized across controls,
# a separate set of genotype changes and DNA per biological pool.
# Inputs: 43a sequence and ATAC metadata, 03a PC1 and 03b assay panels,
# 40a paired DNA percentages and library labels from 01a and 02a.
# Outputs: 43_specificity/tables/{features,dna}.rds
# Working directory: research/R
# Rscript 43_specificity/section_43b_starting_context.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/age_effects.R")
tables <- "43_specificity/tables"
sites <- readRDS(file.path(tables,"sequence.rds"))
position <- sites$panel_index + 1L
tracks <- primary_tracks()
pools <- dna_pools()
marks <- c("atac","ub","ac","me3","k36me2","k36me3","ring","z","zac","zub","gst")
data.table::setDTthreads(1)

# 1. Match the source's single precision sums and elementary log2. On
# this grid rounding can create ties that enter a quantile of the design.
# Keep the direct R calculation beside the single precision library kernel.
np <- reticulate::import("numpy", convert = FALSE)
log_signal <- function(matrix) {
  total <- Reduce(function(a,b) float32(a + b), as.list(as.data.frame(matrix)))
  mean_signal <- float32(total / ncol(matrix))
  shifted <- float32(mean_signal + .25)
  single <- array_from_file(np$log2(np$array(shifted, dtype = "float32")))
  stopifnot(max(abs(single - log2(shifted))) < 2e-6)
  single
}
mean_rank <- function(matrix) rowMeans(apply(matrix,2,rank,ties.method = "average") / nrow(matrix))
controls <- filter(tracks, stage=="adult", mark=="atac", condition=="ctrl")
core <- read_panel("atac","core")
stopifnot(all(core$row[position]==sites$row), all(core$center[position]==sites$center))
atac_control <- as.matrix(core[position,controls$track])
print(head(data.frame(sites[c("row","direction")], log_atac = log_signal(atac_control),
                      rank_atac = mean_rank(atac_control))))
sites$log_width <- log(core$width[position])

# 2. For each mark compare the log of the mutant mean with the log of
# the control mean. Keep both mean ranks, calculated over selected sites.
signal_at_summits <- function(panel, window) {
  stopifnot(all(panel$row[position]==sites$row),all(panel$center[position]==sites$center))
  measurements <- list()
  for (mark in marks) {
    for (age in c("adult","P12")) {
      eligible <- tracks$mark == mark & tracks$stage == age
      if (!any(eligible)) next
      control <- as.matrix(panel[position,tracks$track[eligible & tracks$condition=="ctrl"]])
      mutant <- as.matrix(panel[position,tracks$track[eligible & tracks$condition=="mut"]])
      prefix <- paste(age,window,mark,sep="_")
      baseline <- log_signal(control)
      measurements[[paste0(prefix,"_control")]] <- baseline
      measurements[[paste0(prefix,"_effect")]] <- float32(log_signal(mutant) - baseline)
      measurements[[paste0(prefix,"_ctrl_rank")]] <- mean_rank(control)
      measurements[[paste0(prefix,"_mut_rank")]] <- mean_rank(mutant)
    }
  }
  as.data.frame(measurements, check.names = FALSE)
}
core_features <- signal_at_summits(core,"core")
local_features <- signal_at_summits(read_panel("atac","local"),"local")
features <- bind_cols(sites,core_features,local_features)

# 3. Find the 25 kb compartment containing the center. Missing bins or
# a missing value in any of the three tracks leave the mean unobserved.
for (age in c("P13","adult")) {
  pc <- data.table::fread(file.path("03_regions/tables",paste0(age,"_pc1.tsv.gz")),
                         data.table = FALSE,na.strings="NA")
  bins <- paste(pc$chrom,pc$start)
  stopifnot(!anyDuplicated(bins))
  k <- match(paste(sites$chrom, (sites$center %/% 25000L) * 25000L),bins)
  for (label in c("ctrl","mut")) {
    fields <- grep(paste0("^",label,"_M"),names(pc),value = TRUE)
    stopifnot(length(fields)==3)
    features[[paste0(age,"_PC_",label)]] <- rowMeans(pc[k,fields])
  }
  cat(age, sum(is.na(k)), "centers without a matching compartment\n")
}

# 4. Use the float32 exchange values from the paired analysis. The first
# four P12 controls define the young baseline. In adults keep control
# batches separate so the other batch can test a matched comparison.
source_dna <- readRDS("40_spatial/panels/atac_percent.rds")
dna <- list()
young <- pools$stage == "P12"
ctrl <- pools$condition == "control"
for (zone in c("core","flank")) {
  dna[[zone]] <- list()
  for (mark in c("mc","hmc")) {
    values <- float32(source_dna[[zone]][[mark]][position,,drop=FALSE])
    stopifnot(all(is.finite(values)))
    colnames(values) <- pools$sample_id
    dna[[zone]][[mark]] <- values
    suffix <- paste(zone,if (mark=="mc") "m" else "h",sep="_")
    baseline <- rowMeans(values[,young & ctrl])
    features[[paste0("young_",suffix)]] <- baseline
    features[[paste0("young_dx_",suffix)]] <- rowMeans(values[,young & !ctrl]) - baseline
    for (batch in 1:2) {
      use <- !young & ctrl & pools$batch == batch
      features[[paste0("control",batch,"_",suffix)]] <- rowMeans(values[,use])
    }
  }
}
stopifnot(!anyDuplicated(features[c("chrom","center")]))
saveRDS(features,file.path(tables,"features.rds"))
saveRDS(list(row=sites$row,percent=dna),file.path(tables,"dna.rds"))
cat(nrow(features), "sites and", ncol(features), "measures in",tables,"\n")
