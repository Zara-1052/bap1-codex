# Rscript verification/external/check_45il.R
# All memberships, counts and stored float32 panel fields must agree.
# Sums over up to 112,143 windows have a 2e-8 absolute allowance in
# addition to the 10-digit print precision. Group means use 2e-10 plus
# the corresponding export precision. Retain all marginal rate decisions.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "45_acquisition/tables"
ref <- "../investigations/acquisition/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition")
data.table::setDTthreads(2L)
ev <- list()
population <- c("group","model","signal")
keys <- list(reach_chrom=c(population,"early","late","chrom"),
             reach_splits=c(population,"early","late"),reach=c(population,"measure"),
             reach_differences=c(population,"comparison","measure"),
             rates=c(population,"reference","event"),
             rates_splits=c(population,"reference","event","early","late"),
             panel_check=c("group","early","late","signal"))
for (tag in names(keys)) {
  file <- paste0(tag,if (startsWith(tag,"reach")) ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  stopifnot(!anyDuplicated(x[keys[[tag]]]),!anyDuplicated(y[keys[[tag]]]))
  discrete <- c(keys[[tag]],"n","tiles","dyads","case","control","coordinates","independent_elements",
                grep("^n_",names(y),value=TRUE))
  if (tag=="reach_chrom") discrete <- c(discrete,"adult_down5","adult_up5","interaction_down5","interaction_up5",
                                         "distal","ub_gain","ring_gain","atac_gain","atac_loss","visible","nref")
  if (tag=="panel_check") discrete <- c(discrete,"distal")
  decimal <- setdiff(names(y),discrete)
  ev[[tag]] <- compare_tables(x,y,tag,keys[[tag]],decimal,
    atol=if (tag=="reach_chrom") 2e-8 else 2e-10,
    rtol=if (tag %in% c("reach","reach_differences")) 5.01e-9 else if (tag=="panel_check") 1e-14 else 5.1e-10)
}
for (key in c("panel","panel_cre","windows")) {
  path <- file.path(if (key=="windows") ref else retained,paste0(key,".parquet"))
  x <- readRDS(file.path(tables,paste0(key,".rds")))
  y <- read_parquet(path)
  ev[[key]] <- compare_tables(x,y,key)
}
save_comparison(do.call(rbind,ev),"verification/external/45il.tsv")
