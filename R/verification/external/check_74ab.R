# Rscript verification/external/check_74ab.R
# Check all BED interval keys, channel order and island/peak/gene
# assignments directly before judging rates. Input and bin counts are
# integers. The C and coverage arrays also have a separate digest check.
# Compare P7 accumulators exactly. Allow 2e-10 absolute plus 3e-13
# relative for sums of thousands of double-precision proportions,
# since sequential accumulation and extended precision reduce in a
# different order. Final percentages are tested separately.
source("verification/core/compare.R")
source("74_tet_reads/position_sums.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference"
dest <- "verification/external"
results <- list()
fields <- c("group","window","chrom","start","end")
targets <- read_parquet(file.path(dest,"iterations/73/targets.parquet"))
results$targets <- compare_tables(direct_windows()[fields],targets,"target intervals",fields)
sums <- lapply(chromosomes,function(chr) readRDS(file.path(direct_root,"sums",paste0(chr,".rds"))))
log <- readLines(file.path(old,"logs/direct_final.log"))
records <- grep("^chr[0-9]+ r",log,value=TRUE)
fields <- strsplit(gsub(" +"," ",gsub("\\[|\\]","",records))," ",fixed=TRUE)
inputs <- as.data.frame(do.call(rbind,fields))
names(inputs) <- c("chrom","mode",pc_channels)
inputs[pc_channels] <- lapply(inputs[pc_channels],as.numeric)
support <- read_tsv(file.path(direct_tables,"channel_support.tsv"))
results$inputs <- compare_tables(support[names(inputs)],inputs,"run totals",c("chrom","mode"))
keys <- c("chrom","mode","group","window")
positions <- dplyr::bind_rows(lapply(sums,"[[","position"))
cols <- setdiff(names(positions),c(keys,"support","reference","n",grep("_n$|_conflict$",names(positions),value=TRUE)))
results$position <- compare_tables(positions,file.path(old,"results/direct_position_sums.tsv.gz"),
                        "common positions",c(keys,"support"),cols,2e-10,3e-13)
strata <- dplyr::bind_rows(lapply(sums,"[[","bins"))
results$strata <- compare_tables(strata,read_parquet(file.path(old,"results/direct_bins.parquet")),
                                "P7 strata",c(keys,"stratum"))
save_comparison(do.call(rbind,results),file.path(dest,"74ab.tsv"))
