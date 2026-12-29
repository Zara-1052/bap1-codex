# 46_ring_dna/section_46q_matched_groups.R
# Can differences between writer gains and other peaks persist at similar baseline DNA?
# Unit: a weighted summit in an activity or RING1B comparison.
# Inputs: 46k summit features and complementary control halves.
# Outputs: 46_ring_dna/tables/{weights.rds,weights_support.tsv,
# weights_balance.tsv.gz,weights_effects.tsv.gz}.
# Working directory: research/R
# Rscript 46_ring_dna/section_46q_matched_groups.R

source("46_ring_dna/balance_terms.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"properties.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
jobs <- expand.grid(comparison=comparisons,panel=c("ring","ub"),stringsAsFactors=FALSE)

# 1. Trace one comparison. Hold H2AK119ub gain fixed, choose active sites
# and compare RING1B gain to a nonsignificant RING1B result. The first
# DNA half supplies the matching measurements. The second is held out.
group <- matching_population(sites,"ub","active")
active <- sites[group$index, ]
design <- balance_variables(active,"active",1L)
test <- held_features(active,2L)
print(table(active$ring_direction,group$case))
print(head(data.frame(design$values[c("core_adult_total","core_P12_total")],test[,"core_adult_total_d"])))

# 2. The eligibility set is unchanged across the seven specifications.
# Preserve weak support even when the fitted weights reduce mean imbalance.
estimate <- function(panel,question) {
  chosen <- matching_population(sites,panel,question)
  x <- sites[chosen$index, ]
  case <- chosen$case
  np <- reticulate::import("numpy",convert=FALSE)
  weighted_mean <- function(weights,measurements)
    array_from_file(np$matmul(np$array(weights),np$asfortranarray(measurements)))
  effects <- weights <- balance <- support <- list()
  for (split in 1:2) {
    terms <- balance_variables(x,question,split)
    outcomes <- held_features(x,3L-split)
    design <- as.matrix(terms$values)
    sd <- sqrt(colMeans(sweep(design,2L,colMeans(design))^2))
    for (model in balance_models) {
      selected <- terms$sets[[model]]
      fit <- fit_overlap(terms$values[selected],case)
      tag <- data.frame(panel,comparison=question,select=split,evaluate=3L-split,model)
      summary <- data.frame(tag,n1=sum(case),n0=sum(!case),ess1=1/sum(fit$a^2),ess0=1/sum(fit$b^2),
                           max1=max(fit$a),max0=max(fit$b),fit$diagnostics)
      j <- length(support)+1L
      support[[j]] <- summary
      weights[[j]] <- data.frame(tag,row_index=chosen$index-1L,left=fit$a,right=fit$b,row.names=NULL)
      # Report balance on excluded terms too. No imbalance ratio exists
      # for a variable with zero variance.
      l <- weighted_mean(fit$a,design)
      r <- weighted_mean(fit$b,design)
      balance[[j]] <- data.frame(tag,predictor=colnames(design),included=colnames(design) %in% selected,
            left=l,right=r,imbalance=ifelse(sd>0,(l-r)/sd,NA_real_),row.names=NULL)
      high <- weighted_mean(fit$a,outcomes)
      low <- weighted_mean(fit$b,outcomes)
      effects[[j]] <- data.frame(summary,outcome=colnames(outcomes),high,low,difference=high-low,
                                 chr_lo=NA_real_,chr_hi=NA_real_,row.names=NULL)
    }
  }
  diagnostics <- dplyr::bind_rows(support)
  cat(panel,question,"smallest effective size",min(diagnostics$ess1,diagnostics$ess0),"\n")
  list(summary=diagnostics,effects=dplyr::bind_rows(effects),weights=dplyr::bind_rows(weights),
       balance=dplyr::bind_rows(balance))
}
results <- parallel::mclapply(seq_len(nrow(jobs)),function(i) estimate(jobs$panel[i],jobs$comparison[i]),
                              mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(jobs[bad, ]);stop(results[[bad[1]]])}
support <- dplyr::bind_rows(lapply(results,"[[","summary"))
print(table(support$model,support$status))
write_precise(support,file.path(tables,"weights_support.tsv"))
write_precise(dplyr::bind_rows(lapply(results,"[[","effects")),file.path(tables,"weights_effects.tsv.gz"))
write_precise(dplyr::bind_rows(lapply(results,"[[","balance")),file.path(tables,"weights_balance.tsv.gz"))
saveRDS(dplyr::bind_rows(lapply(results,"[[","weights")),file.path(tables,"weights.rds"))
cat("All comparisons including weak fits saved in",tables,"\n")
