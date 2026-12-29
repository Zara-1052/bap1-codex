# 53_sequence/section_53r_amount_and_share.R
# Does the local 5hmCG association follow the amount of total modified CG?
# Unit: a pair of samples in one window, before combining chromosomes.
# Inputs: 53g fixed labels, 53d predictors, 45f annotation, 01c and 45t counts, 53f mm9 agreement.
# Outputs: 53_sequence/decomposition/{lab,He}/chr*.rds and tables/decomposition_*_index.tsv.gz
# Working directory: research/R
# Rscript 53_sequence/section_53r_amount_and_share.R

source("53_sequence/amount_share.R")
root <- "53_sequence/decomposition"
tables <- "53_sequence/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
pools <- dna_pools()
scores <- read_preferences()
sources <- c("lab","He")
for (dataset in sources) dir.create(file.path(root,dataset),recursive=TRUE,showWarnings=FALSE)

# 1. Define the windows once per screen. Compare the same two interleaved
# measurements in every subgroup. In He, require three reads in each of
# eight animal-assay combinations and retain at least two sites per region.
by_chromosome <- function(chr) {
  q <- word_population(chr)
  q$full_end <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))$full_end
  annotation <- readRDS(file.path("45_acquisition/annotations",paste0(chr,".rds")))
  splits <- setNames(lapply(age_screens,function(key) composition_groups(chr,q,annotation,key,pools)),age_screens)
  public <- source_indices(chr,q)
  he <- he_dyads(chr,public$common)
  measured <- public$exact & rowSums(he$depth<3L)==0L
  size <- tabulate(q$region[measured],nrow(q$windows))
  covered <- measured & size[q$region]>=2L
  lab <- lab_measurements(chr,q)
  receipts <- list()
  for (dataset in sources) {
    use <- if (dataset=="lab") seq_along(q$region) else which(covered)
    selected <- q$region[use]
    design <- composition_design(scores$profiles["primary",q$code[use]+1L,chemical_features],selected)
    if (dataset=="lab") stopifnot(all(design$n==q$windows$n))
    flags <- lapply(splits,function(z) {
      mat <- do.call(cbind,lapply(z$groups,function(x) x[design$window]))
      storage.mode(mat) <- "double"
      mat
    })
    # 2. The same held-out pair can occur under another independent
    # screen. Compute its contributions once and sum for all four masks.
    cache <- rows <- values <- list()
    samples <- if (dataset=="lab") stage_names else c("He7","He79")
    for (split in age_screens) {
      n <- crossprod(flags[[split]],cbind(1,design$n))
      for (sample in samples) for (typed in if (dataset=="lab") c(FALSE,TRUE) else FALSE) {
        series <- if (typed) "lab_typed" else dataset
        if (dataset=="lab") {
          index <- splits[[split]]$held[sample, ]
          identity <- paste(series,sample,paste(index,collapse="_"))
        } else identity <- sample
        if (is.null(cache[[identity]])) {
          if (dataset=="lab") {
            # The typed definition discards the unassigned component
            # of modified CG. Both measurements use the same CpGs.
            offset <- 5*(index-1L)
            hydroxyl <- lab[,offset+3L]
            total <- if (typed) lab[,offset+2L]+hydroxyl else lab[,offset+1L]
            pair <- cbind(total[,1],hydroxyl[,1],total[,2],hydroxyl[,2])
          } else {
            columns <- if (sample=="He7") 1:4 else 5:8
            pair <- he$value[use,columns]
          }
          moments <- composition_moments(pair,design)
          cache[[identity]] <- lapply(flags,function(m) crossprod(m,moments))
        }
        present <- n[,1]>0
        j <- length(rows)+1L
        rows[[j]] <- data.frame(chrom=chr,series,group=rownames(n)[present],split,sample,
                                windows=n[present,1],dyads=n[present,2],row.names=NULL)
        values[[j]] <- cache[[identity]][[split]][present, ,drop=FALSE]
      }
    }
    meta <- dplyr::bind_rows(rows)
    value <- do.call(rbind,values)
    alternate <- endsWith(meta$group,"_restored")
    meta$index <- ave(seq_len(nrow(meta)),alternate,FUN=seq_along)-1L
    stopifnot(nrow(value)==nrow(meta),!anyDuplicated(meta[c("series","group","split","sample")]))
    path <- file.path(root,dataset,paste0(chr,".rds"))
    saveRDS(list(meta=meta,values=value),path)
    receipts[[dataset]] <- meta[!alternate, ]
    cat(chr,dataset,sum(!alternate),"summaries and",sum(alternate),"endpoint probes\n")
  }
  receipts
}
parts <- parallel::mclapply(paste0("chr",1:19),by_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
for (dataset in sources) {
  index <- dplyr::bind_rows(lapply(parts,"[[",dataset))
  index$record <- seq_len(nrow(index))-1L
  write_precise(index,file.path(tables,paste0("decomposition_",dataset,"_index.tsv.gz")))
  cat(dataset,nrow(index),"rows saved in",root,"\n")
}
