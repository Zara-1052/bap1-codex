# 57_em/section_57r_matched_support.R
# Can loci with different normal trajectories be compared at the same initial levels?
# Unit: a CpG in one disjoint group, weighted within the written 8-mer.
# Inputs: 57a, c and f. Opposite adult batch for calibration and separate external controls.
# Outputs: 57_em/tables/balance_support.tsv, matching_inputs.rds and balance_weights.rds.
# Working directory: research/R
# Rscript 57_em/section_57r_matched_support.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/matching_profiles.R")
data <- em_panel()
registry <- readRDS(file.path(em_tables,"reference_P39.rds"))
design <- readRDS(file.path(em_tables,"design.rds"))
comparisons <- em_comparisons[1:5]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
general <- data$min_depth>=3L
outside <- normal_matching(registry,design)
covariates <- lapply(1:2,function(batch)
    cbind(other_batch(registry,data$percent,design,batch),outside$covariates))
saveRDS(list(covariates=covariates,special=outside$valid),file.path(em_tables,"matching_inputs.rds"))

# 1. For screen 11 measure batch 2. Inspect one motif present on both
# sides. The initial mass in each group is the smaller of the two counts.
# Calibration tilts this mass toward sites where measurements overlap.
masks <- screen_sites(data$panel,"11")
rows <- which(general & (masks$gain | masks$stable))
case <- masks$gain[rows]
word <- data$panel$code[rows]
x <- matching_matrix(covariates[[2]][rows,],level_terms)
example <- stratified_overlap(x,case,word)
probe <- head(which(example$included & word==word[which(example$included)[1]]),8)
print(data.frame(data$panel[rows[probe],c("chrom","pos0","code")],gain=case[probe],
           x[probe,1:3],initial=example$initial[probe],final=colSums(example$weights)[probe]))
print(example$diagnostics)

# 2. Fit each set of weights once. The unweighted analysis has one
# common stratum. In the chromatin comparisons no_motif also pools
# sequences but balances the starting levels and observed changes.
balance_screen <- function(screen) {
  batch <- test_batch(screen)
  masks <- screen_sites(data$panel,screen)
  fits <- records <- list()
  for (arms in comparisons) {
    case <- arms[1]
    other <- arms[2]
    first <- masks[[case]]
    second <- masks[[other]]
    stopifnot(!any(first & second))
    options <- weight_options(case)
    for (model in names(options)) {
      selected <- general & (first | second)
      if (model %in% c("shared_motif","independent","joint")) selected <- selected & outside$valid
      i <- which(selected)
      strata <- if (model %in% c("unweighted","no_motif")) rep(0L,length(i)) else data$panel$code[i]
      x <- matching_matrix(covariates[[batch]][i,],options[[model]])
      fit <- stratified_overlap(x,first[i],strata)
      weight <- colSums(fit$weights)
      stopifnot(all((weight>0)==fit$included),abs(sum(weight)-2)<1e-9)
      tag <- paste(case,other,model)
      info <- data.frame(screen,test_batch=batch,case,other,model)
      records[[tag]] <- data.frame(info,fit$diagnostics)
      fits[[tag]] <- list(info=info,rows=i,case=first[i],weight=weight,terms=options[[model]],
             slopes=fit$slopes,intercepts=fit$intercepts)
    }
  }
  cat(screen,length(fits),"comparisons\n")
  list(support=bind_rows(records),fits=fits)
}
answers <- parallel::mclapply(age_screens,balance_screen,mc.cores=min(4L,workers))
names(answers) <- age_screens
bad <- which(!vapply(answers,is.list,TRUE))
if (length(bad)) stop(age_screens[bad[1]]," ",answers[[bad[1]]])

# 3. Retain failed support in the same table. An individual with zero
# weight remains indexed for inspection, even though it contributes no mass.
support <- bind_rows(lapply(answers,"[[","support"))
print(table(support$model,support$status))
print(head(support[order(support$ess_case),c("screen","case","other","model","ess_control","ess_case",
                                         "strata","max_weight","max_standardized")]))
write_precise(support,file.path(em_tables,"balance_support.tsv"))
saveRDS(lapply(answers,"[[","fits"),file.path(em_tables,"balance_weights.rds"))
cat(nrow(support),"balances saved in",em_tables,"\n")
