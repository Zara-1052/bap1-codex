# 68_amount/section_68nm02_chromosome_products.R
# Does restricting the lab data to the same observed dyads change the estimates?
# Unit: one within-window or within-dyad model by chromosome and screen.
# Inputs: linked laboratory and public counts in 68ns01 and sequence scores in 53d.
# Outputs: 68_amount/moments/{core,laboratory,support,specificity}/chr*.rds.
# Working directory: research/R
# Rscript 68_amount/section_68nm02_chromosome_products.R

source("68_amount/analysis_sets.R")
profile <- read_preferences()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
# These two optional subsets let the reader rerun one sensitivity or
# chromosome. A plain invocation recomputes every model.
comparisons <- strsplit(Sys.getenv("BAP1_NANO_STAGES",paste(names(stages),collapse=",")),",")[[1]]
chromosomes <- strsplit(Sys.getenv("BAP1_NANO_CHROMS",paste(autosomes,collapse=",")),",")[[1]]
stopifnot(all(comparisons %in% names(stages)),all(chromosomes %in% autosomes),
          !anyDuplicated(comparisons),!anyDuplicated(chromosomes))
for (stage in comparisons) dir.create(dirname(moment_path(stage,"chr1")),recursive=TRUE,showWarnings=FALSE)

# 1. Read the original site assignment once per chromosome. Estimate
# all panel-specific sums afresh. Each version reapplies its own
# two-site rule, even when the starting window set remains constant.
collect_models <- function(chr) {
  d <- linked_chrom(chr)
  results <- list()
  for (stage in comparisons) {
    models <- lapply(stages[[stage]],function(version) chromosome_models(chr,d,version,profile))
    meta <- dplyr::bind_rows(lapply(models,"[[","meta"))
    products <- unlist(lapply(models,"[[","products"),recursive=FALSE,use.names=FALSE)
    key <- c("version","kind","group","split","sample")
    stopifnot(!anyDuplicated(meta[key]),length(products)==nrow(meta),all(meta$dyads>=2*meta$tiles))
    path <- moment_path(stage,chr)
    saveRDS(list(meta=meta,products=products),path)
    results[[stage]] <- data.frame(chr,stage,rows=nrow(meta),bytes=file.size(path),
                         sha256=digest::digest(file=path,algo="sha256"))
    cat("Saved",nrow(meta),"models to",path,"\n")
  }
  dplyr::bind_rows(results)
}

# 2. Keep complete chromosome files separate for the pilot and for
# omission of one chromosome from every arm of a contrast together.
records <- parallel::mclapply(chromosomes,collect_models,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(records,is.data.frame,TRUE))
if (length(failed)) stop(chromosomes[failed[1]]," ",records[[failed[1]]])
print(dplyr::bind_rows(records))
