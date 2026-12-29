# 29_gene_links/section_29g07_self_adjustment.R
# Can an extended H2A.Z analysis estimate a difference after adjusting for the very same outcome?
# Unit    a regression of local H2A.Z change on local and regional H3K36 predictors
# Inputs  29g05 full designs, 29g06 historical fits and all chromosome omissions
# Outputs 29_gene_links/tables/extension/ duplicate-term audit, marked estimates and separate reduced-design sensitivity
# From research/R in mariner_env run
# Rscript 29_gene_links/section_29g07_self_adjustment.R

library(data.table)
setDTthreads(1L)
source("29_gene_links/local_regression.R")
out <- file.path(link_root,"extension")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
local <- as.data.table(read_panel("ub","local"))
scopes <- c("training","holdout","all")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
field <- "z_d"

# 29g07.1  Identify outcomes already included in the adjustment ----
# In the extended model z_d appears on both sides of the regression.
# Removing the linear effects of the adjustment variables removes the
# entire H2A.Z change. The tiny slope signs are numerical roundoff.
for (mark in k36_marks) {
  terms <- intersect(measurement_targets(mark),c(base_context,extended_context))
  print(terms)
  stopifnot(identical(terms,field))
}

# 29g07.2  Preserve the original design and label the non-informative result ----
# A residual that is identically zero carries no biological evidence
# of absence. Remove the affected contrast from the recommended
# estimates without altering the other outcomes or their uncertainty.
# As a separate sensitivity only, refit after dropping z_d from the
# adjustment matrix while retaining baseline H2A.Z and all other terms.
omit_outcome <- function(definition,populations) {
  x <- populations[[definition]]
  design <- context_design(x,"extended",definition)
  response <- as.matrix(x[,..field])
  residual <- qr.resid(qr(design),response)
  largest <- max(abs(residual))
  stopifnot(largest<1e-11)
  adjusted <- design[,colnames(design)!=field,drop=FALSE]
  stopifnot(ncol(design)==ncol(adjusted)+1L,"z_c" %in% colnames(adjusted))
  separate <- lapply(k36_marks,function(mark) {
    inputs <- paired_predictors(x,mark,local)
    test <- chromosome_slopes(inputs,response,adjusted,x$chrom)
    test$rows[,c("definition","mark","mode","max_abs_original_residual"):=
          list(definition,mark,"extended_without_outcome",largest)]
    test
  })
  setNames(separate,k36_marks)
}
for (scope in scopes) {
  prefix <- paste0("scales_",scope)
  populations <- readRDS(file.path(link_root,paste0(prefix,"_populations.rds")))
  historical <- fread(file.path(link_root,paste0(prefix,".tsv")))
  redundant <- historical$mode=="extended" & historical$target==field
  flagged <- copy(historical)
  flagged[,identifiable:=!redundant]
  columns <- c("slope","se","lo","hi","omit_low","omit_high")
  flagged[redundant,(columns):=NA_real_]
  estimates <- parallel::mclapply(definitions,omit_outcome,populations=populations,mc.cores=workers)
  bad <- which(!vapply(estimates,is.list,TRUE))
  if (length(bad)) stop(definitions[bad[1]]," ",estimates[[bad[1]]])
  names(estimates) <- definitions
  results <- rbindlist(lapply(do.call(c,unname(estimates)),"[[","rows"))
  original <- historical[redundant,.(definition,mark,effect,raw_slope=slope,raw_low=lo,raw_high=hi)]
  comparison <- merge(original,results,by=c("definition","mark","effect"),sort=FALSE)
  stopifnot(nrow(comparison)==sum(redundant),max(abs(comparison$raw_slope))<1e-12)
  print(comparison[effect %in% c("broad_corr","extra_corr"),.(definition,mark,effect,raw_slope,slope,lo,hi)])
  write_precise(flagged,file.path(out,paste0(prefix,"_identified.tsv")))
  write_precise(comparison,file.path(out,paste0(prefix,"_sensitivity.tsv")))
  saveRDS(estimates,file.path(out,paste0(prefix,"_refits.rds")))
}
cat("Saved the self-adjustment diagnostic and separately identified sensitivity in",out,"\n")
