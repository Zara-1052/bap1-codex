# 53_sequence/section_53n_cortical_pairs.R
# Do CpGs in the same window distinguish published methyltransferase perturbations?
# Unit: windows with opposite score classes in one matched external library set.
# Inputs: 46f Gu, 46g Li, 53d scores, 53f assembly checks and 53g site sets.
# Outputs: 53_sequence/cortical_pairs/chr*.rds and tables/pairs_external*_chrom.tsv.gz
# Working directory: research/R
# Rscript 53_sequence/section_53n_cortical_pairs.R

source("53_sequence/sequence_pairs.R")
source("53_sequence/public_measurements.R")
root <- "53_sequence/cortical_pairs"
tables <- "53_sequence/tables"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
validate_li_gu()
scores <- read_preferences()
predictors <- c("A","B","TM","rescue_A","shift_A","D1")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Each group has two observations. For the six neonatal Li controls,
# average the three odd and the three even replicates. This is a pairing
# rule and does not establish a shared animal between genotypes.
external_comparisons <- function(chr,location) {
  index <- source_indices(chr,location)
  li <- li_dyads(chr,index$all)
  gu <- gu_dyads(chr,index$common)
  late <- rowSums(li$depth[,1:4]<5)==0
  early <- rowSums(li$depth[,5:12]<2)==0
  birth <- (li$value[,5:6]+li$value[,7:8]+li$value[,9:10])/3
  result <- list(Li39=list(first=li$value[,1:2],last=li$value[,3:4],valid=late),
                 Li0=list(first=birth,last=li$value[,11:12],valid=early))
  for (j in 1:3) {
    name <- c("Gu_a1","Gu_a2","Gu_dN")[j]
    result[[name]] <- list(first=gu$value[,1:2],last=gu$value[,2*j+1:2],valid=index$exact & gu$complete)
  }
  result
}
# 2. Keep both possible assignments of external replicate numbers.
# Weight them equally after each high versus low comparison. A common
# pair of terms is available because these assays report total CG.
match_external <- function(chr) {
  location <- word_population(chr)
  studies <- external_comparisons(chr,location)
  sets <- setNames(lapply(c("00",age_screens),function(s) pair_populations(location,chr,s)),c("00",age_screens))
  rows <- list()
  for (contrast in names(studies)) {
    study <- studies[[contrast]]
    valid <- study$valid
    first <- study$first[valid, ]/100
    last <- study$last[valid, ]/100
    observations <- array(0,c(sum(valid),2,2,2))
    observations[,1, ,1] <- first
    observations[,2, ,1] <- last
    observations[, , ,2] <- 1-observations[, , ,1]
    stopifnot(all(is.finite(observations)),min(observations)>=0,max(observations)<=1)
    forward <- single_site_products(observations,"TU")
    observations[,2, , ] <- observations[,2,2:1, ]
    reverse <- single_site_products(observations,"TU")
    features <- preference_pairs(scores,location$code[valid],location$shift[valid])
    for (feature in predictors) {
      selection <- paired_windows(features[[feature]],location$region[valid])
      if (is.null(selection)) next
      a <- compare_pair_classes(forward,selection,"TU",2L)
      b <- compare_pair_classes(reverse,selection,"TU",2L)
      average <- (a+b)/2
      for (split in names(sets)) {
        metadata <- data.frame(method="external",population="dnmt",feature,split,contrast)
        rows[[length(rows)+1L]] <- sum_pair_groups(chr,metadata,sets[[split]],selection,average)
      }
    }
    cat(chr,contrast,sum(valid),"eligible sites\n")
  }
  path <- file.path(root,paste0(chr,".rds"))
  saveRDS(dplyr::bind_rows(rows),path)
  path
}
parts <- parallel::mclapply(paste0("chr",1:19),match_external,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(vapply(parts,inherits,TRUE,"try-error"))
if (length(bad)) stop(parts[[bad[1]]])
result <- dplyr::bind_rows(lapply(parts,readRDS))
alternative <- endsWith(result$group,"_restored")
write_precise(result[!alternative, ],file.path(tables,"pairs_external_chrom.tsv.gz"),13L)
write_precise(result[alternative, ],file.path(tables,"pairs_external_ends_chrom.tsv.gz"),13L)
cat("Saved",sum(!alternative),"comparisons and",sum(alternative),"gene-end checks in",tables,"\n")
