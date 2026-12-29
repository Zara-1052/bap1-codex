# Follow the reading example to individual CpGs and verify the two
# threshold versions retain the same pairs across every location mask.
source("verification/contacts/architecture.R")
source("shared/measurements.R")
pair <- readRDS("36_architecture/tables/window_matches.rds")$matches$mid$pairs[1]
site <- read_sites(pair$chrom)
m <- readRDS("36_architecture/tables/site_masks_exact.rds")[[pair$chrom]]
gain <- m$row[m$idx == pair$gain_idx]
loss <- m$row[m$idx == pair$loss_idx]
sample <- "evoC-Bap1-P12-ctrl-F-1"
print(head(data.table(pos = site$pos[gain], hmc_percent = site$milli[gain,sample,"hmc"] / 10)))
delta <- mean(site$milli[gain,sample,"hmc"]) / 10 - mean(site$milli[loss,sample,"hmc"]) / 10
s <- readRDS("36_architecture/tables/matched.rds")$samples
print(s[match == "mid" & mode == "value" & track == paste0(sample, "_hmc")])
t <- fread(file.path(tables36, "sites_exact.tsv.gz"))[mask == "all"]
stored <- t[[paste0(sample, "_hmc")]]
stored_delta <- stored[match(pair$gain_idx,t$idx)] - stored[match(pair$loss_idx,t$idx)]
stopifnot(abs(delta - stored_delta) < 1e-10)
print(c(zero_based_gain = pair$gain_idx, zero_based_loss = pair$loss_idx, contrast = delta))
a <- fread(file.path(tables36, "within_support.tsv.gz"))
b <- fread(file.path(tables36, "within_exact_support.tsv.gz"))
write_comparisons(list(check_columns(b,a,"complete and excluded pairs",
            keys=c("mask","chrom","gain_idx","loss_idx"),fields="both")), "36_reader.tsv")
