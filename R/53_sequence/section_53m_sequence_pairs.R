# 53_sequence/section_53m_sequence_pairs.R
# Within the same window, is the mutant response different at high- and low-score CpGs?
# Unit: opposite samples at a high and low sequence preference in a 500 bp window.
# Inputs: 53d score profiles, 53g windows, 01c integer counts and pool labels.
# Outputs: 53_sequence/tables/pairs_{main,depth5,strong}_chrom.tsv.gz and separate
# full-end sensitivity rows, plus 53_sequence/pairs/chr*.rds for unrounded values.
# Working directory: research/R
# Rscript 53_sequence/section_53m_sequence_pairs.R

source("53_sequence/sequence_pairs.R")
pairs_dir <- "53_sequence/pairs"
tables <- "53_sequence/tables"
dir.create(pairs_dir,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
scores <- read_preferences()
pools <- dna_pools()
modes <- c("main","depth5","strong")
short <- c("A","TM","E1")

# 1. The primary choice requires opposite preferences at least half
# a reference SD apart from the mean on each side. Repeat with one
# SD and separately after requiring five calls in every DNA pool.
run_chromosome <- function(chr) {
  pop <- word_population(chr)
  y <- lab_measurements(chr,pop)
  state <- fractions(y)
  good <- rowSums(y[,seq(5,80,5)]<5)==0
  score <- preference_pairs(scores,pop$code,pop$shift)
  rows <- list()
  for (split in c("00","batch",age_screens)) {
    sets <- pair_populations(pop,chr,split)
    sets$stable <- NULL
    use <- which(Reduce("|",sets)[pop$region])
    region <- pop$region[use]
    pair <- lab_pair(state[use, , ,drop=FALSE],split,pools)
    # 2. Restrict the alternate-halves control and two sensitivities
    # to the specified three predictors and two contrasts.
    basis <- list()
    for (method in modes) {
      terms <- if (method!="main" || split=="batch") short else names(score)
      available <- if (method=="depth5") good[use] else rep(TRUE,length(use))
      cut <- if (method=="strong") 1 else .5
      basis[[method]] <- lapply(score[terms],function(v) paired_windows(v[use],region,cut,available))
    }
    for (contrast in names(times)) {
      if (split=="batch" && !contrast %in% c("adult","normal")) next
      products <- single_site_products(pair[,times[[contrast]], , ,drop=FALSE])
      for (method in modes) {
        if (method!="main" && !contrast %in% c("adult","normal")) next
        for (feature in names(basis[[method]])) {
          selected <- basis[[method]][[feature]]
          if (is.null(selected)) next
          observed <- compare_pair_classes(products,selected)
          metadata <- data.frame(method,population="lab",feature,split,contrast)
          rows[[length(rows)+1L]] <- sum_pair_groups(chr,metadata,sets,selected,observed)
          if (chr=="chr19" && method=="main" && split=="11" && contrast=="adult" && feature=="A")
            print(head(data.frame(window=selected$selected,high=selected$nh,low=selected$nl,
                              observed[,c("T_h0","T_l0","odds_TU_p","odds_TU_q")])))
        }
      }
    }
    cat(chr,split,length(rows),"sets accumulated\n")
  }
  path <- file.path(pairs_dir,paste0(chr,".rds"))
  result <- dplyr::bind_rows(rows)
  stopifnot(!anyDuplicated(result[c("group","method","feature","split","contrast")]))
  saveRDS(result,path)
  path
}
parts <- parallel::mclapply(paste0("chr",1:19),run_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(vapply(parts,inherits,TRUE,"try-error"))
if (length(bad)) stop(parts[[bad[1]]])
records <- dplyr::bind_rows(lapply(parts,readRDS))
for (method in modes) {
  reported <- records$method==method & !endsWith(records$group,"_restored")
  write_precise(records[reported, ],file.path(tables,paste0("pairs_",method,"_chrom.tsv.gz")),digits=13L)
  cat(method,sum(reported),"chromosome rows\n")
}
write_precise(records[endsWith(records$group,"_restored"), ],file.path(tables,"pairs_ends_chrom.tsv.gz"),13L)
cat("Saved cross-products and support in",tables,"\n")
