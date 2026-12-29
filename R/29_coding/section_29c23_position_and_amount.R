# 29_coding/section_29c23_position_and_amount.R
# Does the pooled H3K27me3 difference reflect changes within genes or more signal at different genes?
# Unit    one gene with a weighted high and low internal block group, measured in one library
# Inputs  29c15 profiles, 29c17 weights, 29c18 independent effect checks and 29c22 marker overlaps
# Outputs 29_coding/tables/within_contribution_* summary, gene and sample components
# From research/R in mariner_env run
# Rscript 29_coding/section_29c23_position_and_amount.R

library(data.table)
setDTthreads(1L)
source("29_coding/amount_components.R")
out <- within_out
data <- load_blocks("map30")
d <- data$blocks
peaks <- fread(file.path(study_tables,"within_influence_peaks.tsv.gz"))
reference <- fread(stage_name("within_orientation","effects"))
weights <- orientation_weights()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
stopifnot(identical(peaks$block,d$block))
scenarios <- data.table(rule="sequence",half="none")
rules <- c("baseline","both")
if (study_stage=="all") rules <- c(rules,"combined","complete")
scenarios <- rbind(scenarios,CJ(rule=rules,half=names(halves)))
options <- data.table(subset=c("all","all","observed","no_me3"),zero=c("carry","half","carry","carry"))

# 29c23.1  Inspect a gene's two sides in one adult measurement ----
# The two components sum to the change on the log2 ratio scale.
# The fixed-weight and unweighted fractions are separate percentage-
# point differences, less sensitive to which genes have most signal.
w <- block_assignments(d,weights)
example <- gene_terms(d,w)
arms <- gene_arms(data$signal$adult,w,example$sum_by)
print(example$genes[1L])
print(arms[1L,,])
check <- amount_components(arms,example$genes$mass)
print(head(check$values))
print(colMeans(check$values[,amount_metrics,with=FALSE]))

# 29c23.2  Assess baseline splits on the unused replicate numbers ----
# A gene with no signal on either side in a sample has an undefined
# fraction. Compare carrying the other group's fraction, setting it
# to half and requiring positive signal in every tested sample.
decomposition <- function(i) {
  rule <- scenarios$rule[i]
  half <- scenarios$half[i]
  w <- block_assignments(d,weights,rule,half)
  grouping <- gene_terms(d,w)
  q <- grouping$genes
  q[,adult_ever_any:=grouping$sum_by((rowSums(w)>0)*peaks$adult_ever)>0]
  index <- if (half %in% names(halves)) halves[[opposite[[half]]]] else 1:8
  records <- genes <- samples <- list()
  for (j in seq_len(nrow(options))) {
    option <- options[j]
    key <- cbind(data.table(mode="map30",driver="k36",area="internal",match=rule,baseline=half),option)
    comparisons <- list()
    for (assay in c("early","adult")) {
      signal <- data$signal[[assay]][,index,drop=FALSE]
      meta <- data$samples[[assay]][index]
      arms <- gene_arms(signal,w,grouping$sum_by)
      result <- amount_summary(q,arms,meta,option$zero,option$subset)
      stamp <- cbind(key,outcome=assay)
      records[[paste(j,assay)]] <- amount_records(stamp,result$stats)
      if (option$subset=="all" && option$zero=="carry") {
        genes[[assay]] <- cbind(stamp,result$point)
        samples[[assay]] <- cbind(stamp,result$samples)
      }
      comparisons[[assay]] <- result$stats
    }
    # The observed-only gene sets can differ by age. Do not subtract
    # their estimates. Otherwise omit each age-specific sample alone.
    if (option$subset=="observed") next
    before <- comparisons$early
    after <- comparisons$adult
    stopifnot(before$support$genes==after$support$genes)
    support <- copy(after$support)
    support[,any_zero:=NA_integer_]
    difference <- list(center=after$center-before$center,jack=after$jack-before$jack,
        omit=rbind(sweep(after$omit,2L,before$center,"-"),sweep(-before$omit,2L,after$center,"+")),
        support=support)
    records[[paste(j,"interaction")]] <- amount_records(cbind(key,outcome="adult_minus_early"),difference)
  }
  effects <- rbindlist(records)
  original <- effects[zero=="carry" & subset=="all" & metric=="total"]
  ref <- reference[mode=="map30" & area=="internal" & driver=="k36" & match==rule &
                     baseline==half & measure=="ratio"]
  stopifnot(max(abs(original$estimate-ref$estimate[match(original$outcome,ref$readout)]))<1e-9)
  cat(rule,half,nrow(effects),"decomposed effects\n")
  list(summary=effects,genes=rbindlist(genes),samples=rbindlist(samples))
}
parts <- parallel::mclapply(seq_len(nrow(scenarios)),decomposition,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(scenarios$rule[bad[1]]," ",parts[[bad[1]]])
for (which in c("summary","genes","samples")) {
  x <- rbindlist(lapply(parts,"[[",which))
  if (which=="summary") print(x[match=="sequence" & subset=="all" & zero=="carry",
                  .(outcome,metric,estimate,chr_lo,chr_hi,sample_min,sample_max)])
  write_precise(x,stage_name("within_contribution",which,which!="summary"))
}
cat("Saved response components and gene contributions under",out,"\n")
