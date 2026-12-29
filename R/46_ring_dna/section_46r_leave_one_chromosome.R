# 46_ring_dna/section_46r_leave_one_chromosome.R
# Does one chromosome carry the apparent association with RING1B?
# Unit: one holdout half, summit population and omitted autosome.
# Inputs: 46k properties, 46q full fits and variable definitions.
# Outputs: 46_ring_dna/tables/{refit_chromosomes,weights_omissions}.tsv.gz
# Working directory: research/R
# Rscript 46_ring_dna/section_46r_leave_one_chromosome.R

source("46_ring_dna/balance_terms.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"properties.rds"))
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
all_effects <- data.table::fread(file.path(tables,"weights_effects.tsv.gz"),
                                 data.table=FALSE,na.strings="NA")
questions <- c("activity","inactive","active","all_ring")
effects <- all_effects[all_effects$comparison %in% questions, ]
print(with(unique(effects[c("panel","comparison","select","model","status")]),
           table(comparison,status)))

# 1. Reuse full-population hinge terms and centered squares, then drop
# one chromosome. Recompute the variable scales and refit the weights.
# Retain weak subfits so the reader can see where support disappears.
omit_autosomes <- function(panel,question,split) {
  np <- reticulate::import("numpy",convert=FALSE)
  chosen <- matching_population(sites,panel,question)
  x <- sites[chosen$index, ]
  design <- balance_variables(x,question,split)
  outcomes <- held_features(x,3L-split)
  records <- list()
  for (model in balance_models) {
    tag <- data.frame(panel,comparison=question,select=split,evaluate=3L-split,model)
    index <- which(effects$panel==panel & effects$comparison==question &
                   effects$select==split & effects$model==model)
    stopifnot(identical(colnames(outcomes),effects$outcome[index]),length(unique(effects$status[index]))==1L)
    if (!effects$status[index[1]] %in% c("balanced","unweighted")) next
    terms <- design$values[design$sets[[model]]]
    for (chromosome in autosomes) {
      keep <- x$chrom!=chromosome
      fit <- fit_overlap(terms[keep,,drop=FALSE],chosen$case[keep])
      # Subtract the normalized weights before summing, exactly as in
      # the chromosome refit. The retained outcomes are row-major here.
      values <- np$ascontiguousarray(outcomes[keep,,drop=FALSE])
      change <- array_from_file(np$matmul(np$array(fit$a-fit$b),values))
      estimate <- as.data.frame(as.list(setNames(change,colnames(outcomes))))
      smaller <- min(1/sum(fit$a^2),1/sum(fit$b^2))
      records[[length(records)+1L]] <- data.frame(tag,omitted=chromosome,
        min_ess=smaller,balance=fit$diagnostics$status,estimate)
    }
  }
  cat(panel,question,"selection half",split,length(records),"refits\n")
  dplyr::bind_rows(records)
}
jobs <- expand.grid(comparison=questions,panel=c("ring","ub"),select=1:2,stringsAsFactors=FALSE)
fits <- parallel::mclapply(seq_len(nrow(jobs)),function(i)
    omit_autosomes(jobs$panel[i],jobs$comparison[i],jobs$select[i]),mc.cores=workers)
bad <- which(!vapply(fits,is.data.frame,TRUE))
if (length(bad)) {print(jobs[bad, ]);stop(fits[[bad[1]]])}
refits <- dplyr::bind_rows(fits)
print(table(refits$model,refits$balance))
write_precise(refits,file.path(tables,"refit_chromosomes.tsv.gz"))

# 2. The jackknife varies the genomic composition, with all pools held
# fixed. A t interval across these omissions cannot quantify mouse sampling.
key <- c("panel","comparison","select","evaluate","model")
fit_key <- function(x) do.call(paste,c(x[key],sep="/"))
idx <- split(seq_len(nrow(refits)),fit_key(refits))
for (i in split(seq_len(nrow(effects)),fit_key(effects))) {
  if (!effects$status[i[1]] %in% c("balanced","unweighted")) next
  rows <- idx[[fit_key(effects[i[1], ])]]
  stopifnot(identical(refits$omitted[rows],autosomes))
  leave_one <- as.matrix(refits[rows,effects$outcome[i]])
  deviations <- sweep(leave_one,2,colMeans(leave_one))
  half <- qt(.975,18)*sqrt(18/19*colSums(deviations^2))
  effects$chr_lo[i] <- effects$difference[i]-half
  effects$chr_hi[i] <- effects$difference[i]+half
}
print(subset(effects,panel=="ub" & model=="initial_DNA" & outcome=="core_adult_total_d",
             select=c(comparison,evaluate,difference,chr_lo,chr_hi,status)))
write_precise(effects,file.path(tables,"weights_omissions.tsv.gz"))
cat("Refitted weights and one interval per held-out half in",tables,"\n")
