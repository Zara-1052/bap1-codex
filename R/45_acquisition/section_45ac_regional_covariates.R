# 45_acquisition/section_45ac_regional_covariates.R
# Can local RNA or compartment context distinguish similar regulatory windows?
# Unit: one selected 500 bp tile linked to a 25 kb bin.
# Inputs: 45l panel, 34c RNA coverage and 03a PC1 controls and masks.
# Outputs: 45_acquisition/tables/{regional_covariates.rds,regional_missing.tsv}
# Working directory: research/R
# Rscript 45_acquisition/section_45ac_regional_covariates.R

source("45_acquisition/tile_bands.R")
source("shared/decimal_input.R")
tables <- "45_acquisition/tables"
positions <- panel_positions()
rna <- as.data.frame(readRDS("34_regional/tables/rna25_coverage.rds"))
fields <- c("cov_log","cov_change","near_100_change","near_500_change")
key <- function(chr,base) paste(chr,base%/%25000L,sep="/")
data.table::setDTthreads(1L)

# 1. The RNA assignment uses tile start. All centers in this grid fall
# within the same bin. Retain the absent links instead of dropping tiles.
bins <- key(positions$chrom,positions$start)
stopifnot(identical(bins,key(positions$chrom,positions$center)),!anyDuplicated(key(rna$chrom,rna$start)))
i <- match(bins,key(rna$chrom,rna$start))
regional <- cbind(positions,rna[i,fields])
missing <- data.frame(positions,rna=is.na(i))
print(head(positions[is.na(i), ]))

# 2. Compartment links additionally require the age-specific clean flag.
# Use the 03a control mean and mutant minus control difference, without
# reorienting the PC1 axis based on RNA abundance.
for (age in c("adult","P13")) {
  path <- file.path("03_regions/tables",paste0(age,"_pc1.tsv.gz"))
  pc <- data.table::fread(path,data.table=FALSE,na.strings="NA")
  stopifnot(!anyDuplicated(key(pc$chrom,pc$start)))
  k <- match(bins,key(pc$chrom,pc$start))
  missing[[paste0(age,"_absent")]] <- is.na(k)
  missing[[paste0(age,"_mask")]] <- !is.na(k) & !pc$clean[k]
  k[!is.na(k) & !pc$clean[k]] <- NA_integer_
  regional[[paste0(age,"_pc")]] <- pc$wt[k]
  regional[[paste0(age,"_pc_d")]] <- pc$delta[k]
}
print(colSums(is.na(regional)))
saveRDS(regional,file.path(tables,"regional_covariates.rds"))
data.table::fwrite(missing,file.path(tables,"regional_missing.tsv"),sep="\t",na="NA")
cat("Saved context and missingness for",nrow(positions),"tiles in",tables,"\n")
