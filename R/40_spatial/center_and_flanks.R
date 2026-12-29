# 40_spatial/center_and_flanks.R
# Percentage-point matrices have one row per locus and one column per
# library. The typed sum omits modified cytosines of unknown type.
source("shared/measurements.R")
source("shared/precision.R")
metadata <- readRDS("01_measurements/tables/library_qc.rds")
sample_ids <- metadata$sample_id
stopifnot(identical(metadata$stage, rep(c("P12", "adult"), each = 8)),
          all(metadata$condition == rep(c("control","mutant","control","mutant"), each = 4L)),
          all(metadata$sex == rep(c("female","female","male","male"), 4)),
          all(metadata$batch == c(rep(3,8), rep(1:2,4))))
marks <- c("mc","hmc","sum")
assays <- c("atac","ac","ub","me3","ring")
chromosomes <- paste0("chr", 1:19)
fraction_names <- as.vector(rbind(paste0(sample_ids, "_mc"), paste0(sample_ids, "_hmc")))
zones <- c("core","inner","flank","outer")
groups <- c("p12_ctrl","p12_mut","adult_ctrl","adult_mut")

# Extract the two modification matrices in explicit pool order.
fraction_pair <- function(panel) {
  m <- as.matrix(panel[paste0(sample_ids, "_mc")])
  h <- as.matrix(panel[paste0(sample_ids, "_hmc")])
  colnames(m) <- colnames(h) <- sample_ids
  list(mc = m, hmc = h)
}
four_groups <- function(values) {
  means <- lapply(c(1,5,9,13), function(j)
    (values[,j] + values[,j+1] + values[,j+2] + values[,j+3]) / 4)
  out <- do.call(cbind, means)
  colnames(out) <- groups
  out
}
changes <- function(group_means) {
  p12 <- group_means[,2] - group_means[,1]
  adult <- group_means[,4] - group_means[,3]
  cbind(p12, adult, interaction = adult - p12,
        wt_maturation = group_means[,3] - group_means[,1],
        mut_maturation = group_means[,4] - group_means[,2])
}

# Columns are outcomes, rows are libraries. Age-specific designs preserve
# the separate residual variance estimates and degrees of freedom.
genotype_fit <- function(y, age) {
  meta <- metadata[metadata$stage == age, ]
  d <- as.matrix(y)[metadata$stage == age, , drop = FALSE]
  x <- cbind(intercept = 1, mutant = as.numeric(meta$condition == "mutant"),
             male = as.numeric(meta$sex == "male"))
  if (age == "adult") x <- cbind(x, second = as.integer(meta$batch == 2))
  df <- nrow(x) - qr(x)$rank
  inverse <- solve(crossprod(x))
  beta <- inverse %*% crossprod(x, d)
  residual <- d - x %*% beta
  se <- sqrt(colSums(residual^2) * inverse[2,2] / df)
  stopifnot(max(abs(beta[2, ] - (colMeans(d[5:8, , drop = FALSE]) - colMeans(d[1:4, , drop = FALSE])))) < 1e-8)
  data.frame(delta = beta[2, ], se, df, row.names = NULL)
}
age_contrast <- function(y) {
  early <- genotype_fit(y, "P12")
  adult <- genotype_fit(y, "adult")
  variance <- early$se^2 + adult$se^2
  age <- data.frame(delta = adult$delta - early$delta, se = sqrt(variance),
           df = variance^2 / (early$se^4 / early$df + adult$se^4 / adult$df))
  fit <- rbind(early, adult, age)
  fit$effect <- rep(c("p12","adult","interaction"), each = ncol(as.matrix(y)))
  fit$lo <- fit$delta - qt(.975, fit$df) * fit$se
  fit$hi <- fit$delta + qt(.975, fit$df) * fit$se
  fit
}
selected_anchors <- function(assay = "atac") {
  a <- readRDS(file.path("40_spatial/panels", paste0(assay, "_metadata.rds")))
  a <- a[a$selected, ]
  rownames(a) <- NULL
  a
}

# Return the 40 measured columns in the exact order of the archived site
# table. Use explicit NA for unobserved fractions, retaining genuine zeros.
atac_sites <- function(chr, complete_only = FALSE) {
  key <- readRDS(file.path("40_spatial/sites", paste0("atac_", chr, ".rds")))
  if (complete_only) key <- key[key$complete, ]
  site <- read_sites(chr)
  wg <- readRDS(file.path("01_measurements/wgbs", paste0(chr, ".rds")))
  j <- key$reference_index
  stopifnot(all(key$pos == site$pos[j]), all(key$pos == wg$pos[j]))
  fractions <- matrix(aperm(site$milli[j, , , drop = FALSE], c(1, 3, 2)), nrow(key))
  colnames(fractions) <- fraction_names
  pilot <- matrix(aperm(wg$counts[j, , , drop = FALSE], c(1, 3, 2)), nrow(key))
  library <- dimnames(wg$counts)[[2]]
  colnames(pilot) <- as.vector(rbind(paste0(library, "_m"), paste0(library, "_u")))
  list(key = key, fractions = fractions, pilot = pilot)
}
