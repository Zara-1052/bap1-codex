# 87_activity_precision/section_87f_measured_and_repeatable.R
# Is the estimated repeatable covariance possible for the measured assays?
# Unit: a 25 kb bin and one pair of dated chromatin or RNA contrasts.
# Inputs: 87a regional measurements. Outputs: 87_activity_precision/tables/
#          {grid_covariance,grid_slopes,date_eligibility}.tsv
# Working directory: research/R
# Rscript 87_activity_precision/section_87f_measured_and_repeatable.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/partial_slopes.R")
data.table::setDTthreads(1L)
grid <- read_activity("grid")
analysis <- grid_design(grid,"grid")
terms <- analysis$terms
print(analysis$key)
print(head(analysis$marks[,1:6]))

# 1. Remove annotation, coverage and sequence covariates. The initial
# check computes covariance from both chromosome cross-products and
# explicit least-squares residuals at the same positions.
projected <- residual_moments(analysis)
print(head(projected$residual[,1:4]))
pairs <- date_pairs(analysis$key,terms)
measured <- assay_moments(projected$grams$all,pairs)
print(verify_projection(analysis,projected$residual,pairs,measured))
observed <- measured$models$observed
separate <- measured$models[["repeat"]]
print(data.frame(term=terms,observed=diag(observed)[terms],different_dates=diag(separate)[terms],
                 ratio=(diag(separate)/diag(observed))[terms]))

# 2. Inspect exactly which dates supply the U × A covariance. Drop
# shared dates even across different assays. Repeat estimates also
# omit the diagonal within each predictor.
positions <- expand.grid(i=seq_len(nrow(analysis$key)),j=seq_len(nrow(analysis$key)))
eligibility <- data.frame(a=colnames(analysis$marks)[positions$i],b=colnames(analysis$marks)[positions$j],
            permitted=pairs$distinct[as.matrix(positions)])
print(eligibility[grepl("^U_20",eligibility$a) & grepl("^A_20",eligibility$b), ])
write_precise(eligibility,file.path(activity_tables,"date_eligibility.tsv"))
grid_covariance <- data.frame(term=rep(rownames(observed),ncol(observed)),
             other=rep(colnames(observed),each=nrow(observed)),observed=as.vector(observed),
             separate=as.vector(separate),pair_fraction=as.vector(pairs$fraction))
write_precise(grid_covariance,file.path(activity_tables,"grid_covariance.tsv"))

# 3. Nonnegative individual variances are insufficient. A negative
# eigenvalue means a linear combination would have negative variance.
# Preserve the unfit case and do not force a positive covariance.
eigenvalues <- eigen(separate/tcrossprod(sqrt(diag(separate))),symmetric=TRUE,only.values=TRUE)$values
cat("Smallest predictor eigenvalue",min(eigenvalues),"\n")
results <- coefficient_rows(analysis,measured,"all")
print(filter(results,target=="T",term %in% c("U","A","O","R")) %>%
      select(method,term,min_eigen,valid,partial_r,slope))
write_precise(results,file.path(activity_tables,"grid_slopes.tsv"))
cat(nrow(results),"model entries with",sum(!results$valid),"incompatible estimates in",activity_tables,"\n")
