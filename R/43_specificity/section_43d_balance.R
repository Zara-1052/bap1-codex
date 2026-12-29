# 43_specificity/section_43d_balance.R
# Can sites with similar starting signals and sequences show different ATAC responses?
# Unit: a selected lab summit in a reweighted pair of groups.
# Inputs: 43b sequence, signal and DNA context, 21e binomial model.
# Outputs: 43_specificity/tables/overlap_{support.tsv,balance.tsv.gz,weights.rds},
# matching_models.tsv.gz and matching_sets.tsv.
# Working directory: research/R
# Rscript 43_specificity/section_43d_balance.R

source("43_specificity/matching.R")
source("shared/precision.R")
tables <- "43_specificity/tables"
sites <- readRDS(file.path(tables, "features.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))
data.table::setDTthreads(1L)

# 1. Include measured base composition, both CpG denominators, position
# and baseline accessibility. With fractions summing to one omit TT.
structure_terms <- c("gc_core","gc_flank","coverage_core","coverage_flank","cpg_core",
                     "cpg_flank","sites_core","sites_flank","log_width","log_distance",
                     "cgi","protein_body","ctcf_motif","ctcf_peak")
contexts <- grep("^kmer_",names(sites),value=TRUE)
contexts <- contexts[!grepl("_(NX|TT)$",contexts)]
baseline_atac <- c("adult_core_atac_control","adult_local_atac_control","Conc_ctrl")
young <- c("young_core_m","young_core_h","young_flank_m","young_flank_h")
track_names <- function(age,marks,label) {
  c(paste(age,"core",marks,label,sep="_"),paste(age,"local",marks,label,sep="_"))
}
histones <- c(track_names("P12",c("ac","me3","ub"),"control"),
              track_names("adult",c("ac","me3","ub","k36me2","k36me3","ring","z","zac","zub"),"control"))
basic <- c(structure_terms,contexts,baseline_atac)
starting <- c(basic,young,histones)
indicators <- c(baseline_atac,young)
i <- comparison_sites(sites, "loss", "small")
example <- match_groups(sites[i, ],"loss",starting,indicators)
print(example$support)
print(head(example$balance[order(-abs(example$balance$before)), ]))
print(head(data.frame(sites[i,c("row","chrom","center","direction","Fold")],weight=example$signed)))

# 2. The other-batch analysis matches on control DNA from one batch and
# evaluates only the other. Matching on a genotype response changes the
# biological question. It may remove a genuine downstream consequence.
batch_controls <- function(k) paste0("control",k,"_",c("core_m","core_h","flank_m","flank_h"))
models <- list(sequence_ATAC=basic,preexisting=starting,
               DNA1=c(starting,batch_controls(1)), DNA2=c(starting,batch_controls(2)),
               also_match_ub=c(starting,track_names("adult","ub","effect")),
               also_match_ac=c(starting,track_names("adult","ac","effect")),
               also_match_response=c(starting,track_names("adult",c("ac","me3","ub"),"effect")))
groups <- data.frame(case=c("loss","gain","loss","gain","loss"),
                     reference=c("small","small","other","other","gain"))
designs <- data.frame(model=c("sequence_ATAC","preexisting","other_batch_CG","other_batch_CG",
                             "also_match_ub","also_match_ac","also_match_response"),
                      train_batch=c(0L,0L,1L,2L,0L,0L,0L), terms=names(models))
combinations <- data.frame(groups[rep(1:nrow(groups),each=nrow(designs)), ],
                           designs[rep(1:nrow(designs),times=nrow(groups)), ], row.names=NULL)
combinations$key <- with(combinations,paste(case,reference,model,train_batch,sep="_"))
write_precise(combinations,file.path(tables,"matching_sets.tsv"))

# 3. Fit each target population separately. Save the exact signed weight
# of every summit. Sites outside a contrast contribute zero to that column.
fit_comparison <- function(j) {
  spec <- combinations[j, ]
  at <- comparison_sites(sites,spec$case,spec$reference)
  fit <- match_groups(sites[at, ],spec$case,models[[spec$terms]],indicators)
  weight <- numeric(nrow(sites))
  weight[at] <- fit$signed
  cat(spec$key, "effective sizes", round(fit$support$ess_case), round(fit$support$ess_reference),
      "maximum imbalance", fit$support$max_imbalance, "\n")
  tag <- spec[c("case","reference","model","train_batch")]
  list(weight=weight,support=data.frame(tag,fit$support),balance=data.frame(tag,fit$balance),
       model=data.frame(tag,fit$model))
}
fits <- parallel::mclapply(seq_len(nrow(combinations)),fit_comparison,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop("See ",combinations$key[bad[1]], " ",fits[[bad[1]]])
weights <- as.data.frame(setNames(lapply(fits,"[[","weight"),combinations$key))
weights <- data.frame(sites[c("row","chrom","center")],weights)
saveRDS(weights,file.path(tables,"overlap_weights.rds"))
write_precise(dplyr::bind_rows(lapply(fits,"[[","support")),file.path(tables,"overlap_support.tsv"))
write_precise(dplyr::bind_rows(lapply(fits,"[[","balance")),file.path(tables,"overlap_balance.tsv.gz"))
write_precise(dplyr::bind_rows(lapply(fits,"[[","model")),file.path(tables,"matching_models.tsv.gz"))
cat("Saved balance for",nrow(combinations),"comparisons in",tables,"\n")
