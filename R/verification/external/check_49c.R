# Rscript verification/external/check_49c.R
# Compare all final Scientific decisions. Native BFGS iterations, gradients
# and refinement counts are not the same diagnostics in optim and SciPy.
# Check the original SciPy codes separately with verification/dna/replay_49.py.
# Acceptance bound for weights 1e-9 as in match.py. Derived weighted
# measurements allow 1e-8 absolute plus thirteen-digit table rounding.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
source("49_four_dna/site_sets.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
ref <- "../investigations/four_dna/results"
folder <- file.path(tables,"fits")
first <- Sys.getenv("BAP1_FIRST_FITS","verification/dna/iterations/49c_wrong_index/fits")
data.table::setDTthreads(1L)
key <- c("rotation","split","fold","train")
diagnostics <- changes <- ev <- list()
for (case in names(models_by_question)) for (model in models_by_question[[case]]) {
  prefix <- paste(case,model,sep="_")
  file <- paste0(prefix,"_fits.tsv.gz")
  current <- read_tsv(file.path(folder,file))
  old <- read_tsv(file.path(ref,file))
  test <- readRDS(file.path(folder,paste0(prefix,"_support.rds")))
  keep <- c(key,"without_S8","error","n_terms","rank","converged","dual_value","minimum_ess","maximum_weight")
  stopifnot(nrow(current)==if (model=="original") 288L else 576L,all(current$converged),
            all(is.na(current$error)),all(current$minimum_ess>=20 & current$maximum_weight<=.35),
            all(current$max_smd<1e-6),all(old$max_smd<1e-6),
            all(test$accepted),sum(test$restricted)==96L)
  # Source wrote an empty string for a successful fit. R writes NA.
  old$error[old$error==""] <- NA_character_
  ev[[paste0(prefix,"_fit")]] <- compare_tables(current[keep],old[keep],paste0(prefix,"_fit"),key,
                        c("dual_value","minimum_ess","maximum_weight"),atol=1e-8,rtol=5.1e-13)
  diagnostics[[prefix]] <- data.frame(prefix,n=nrow(current),R_stops=sum(!current$bfgs_success),
        SciPy_stops=sum(!old$bfgs_success),R_max_correction=max(current$max_weight_change),
        SciPy_max_correction=max(old$max_weight_change),R_max_score=max(current$final_gradient),
        SciPy_max_score=max(old$final_gradient),R_max_residual=max(current$max_smd),
        SciPy_max_residual=max(old$max_smd))
  file <- paste0(prefix,"_checks.tsv.gz")
  checks <- read_tsv(file.path(folder,file))
  control <- checks[checks$train==1, ]
  for (j in 1:ncol(test$groups)) {
    n <- tabulate(test$groups[,j]+1L,nbins=4L)
    stopifnot(all(n==control$n[control$rotation==j-1L]))
  }
  ev[[paste0(prefix,"_checks")]] <- compare_tables(checks,file.path(ref,file),paste0(prefix,"_checks"),
       c(key,"arm"),setdiff(names(checks),c(key,"without_S8","arm","n")),atol=1e-8,rtol=5.1e-13)
  filename <- paste0(prefix,"_weights.rds")
  weights <- readRDS(file.path(folder,filename))
  archived <- read_parquet(file.path(ref,paste0(prefix,"_weights.parquet")))
  previous <- readRDS(file.path(first,filename))
  id <- c("landmark","train","policy")
  stopifnot(!anyDuplicated(weights[id]),!anyDuplicated(archived[id]))
  for (group in four_arms) {
    weights[[paste0(group,"_nonzero")]] <- weights[[group]]>0
    archived[[paste0(group,"_nonzero")]] <- archived[[group]]>0
  }
  ev[[prefix]] <- compare_tables(weights,archived,prefix,id,four_arms,atol=1e-9)
  stopifnot(identical(weights[id],previous[id]))
  for (policy in c("all","no_S8")) {
    i <- which(weights$policy==policy)
    a <- as.matrix(weights[i,four_arms])
    b <- as.matrix(previous[i,four_arms])
    largest <- which(abs(a-b)==max(abs(a-b)),arr.ind=TRUE)[1, ]
    changes[[length(changes)+1L]] <- data.frame(prefix,policy,rows=length(i),
       changed=sum(a!=b),membership=sum((a>0)!=(b>0)),max_weight_change=max(abs(a-b)),
       landmark=weights$landmark[i[largest[1]]],arm=four_arms[largest[2]])
  }
}
out <- do.call(rbind,changes)
write_precise(out,file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49c_policy_effect.tsv"))
write_precise(do.call(rbind,diagnostics),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49c_optimizers.tsv"))
print(aggregate(cbind(changed,membership)~policy,out,sum))
stopifnot(all(out$changed[out$policy=="all"]==0L))
save_comparison(do.call(rbind,ev),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49c.tsv"))
