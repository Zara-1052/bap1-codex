# 94_chipseeker/section_94c19_workbook_width.R
# Can full-peak width account for a difference in the original promoter calls?
# Unit    A tested full peak, grouped by chromosome for the covariance estimate.
# Inputs  94c15 workbook rows for adult H2AK119ub and ATAC.
# Outputs 94_chipseeker/tables/{workbook_models.rds,workbook_odds.tsv,
#         width_medians.tsv}.
# From research/R in mariner_env with three BLAS threads run
# Rscript 94_chipseeker/section_94c19_workbook_width.R

source("94_chipseeker/workbook_measures.R")
source("94_chipseeker/clustered_logit.R")
assays <- c("adult_H2AK119ub","adult_ATAC")
reference <- "unchanged"
change <- c("up","down")

# 1. The unit here is the full peak carrying its original label, even
# when the same summit window appears more than once. The intercept is
# the below-threshold class. Cluster scores by the peak chromosome.
model_data <- function(label) {
  d <- peak_sample(label)
  d$chr <- d$seqnames
  d$uid <- d$row
  d
}
d <- model_data(assays[1])
promoter <- d$cat=="Promoter"
unadjusted <- feature_odds(d,promoter,adjust=FALSE)
adjusted <- feature_odds(d,promoter,adjust=TRUE)
print(head(adjusted$x))
print(exp(rbind(unadjusted=unadjusted$beta[change],adjusted=adjusted$beta[change])))
print(table(d$cls,promoter))

# 2. The independent review exponentiated both ends of a 1.96-SE
# coefficient interval. This differs slightly from using qnorm(.975).
summarize_ratio <- function(fit,label,formula) {
  beta <- fit$beta[change]
  se <- sqrt(diag(fit$covariance))[change]
  data.frame(label,quantity=paste0("OR cls[T.",change,"] | ",formula),
      estimate=beta,se,est=exp(beta),lo=exp(beta-1.96*se),hi=exp(beta+1.96*se),
      changed_side=abs(beta)>1.96*se,row.names=NULL)
}
fits <- terms <- widths <- list()
for (label in assays) {
  q <- model_data(label)
  for (adjust in c(FALSE,TRUE)) {
    formula <- if (adjust) "prom1 ~ cls + lw + I(lw**2)" else "prom1 ~ cls"
    id <- paste(label,formula)
    fit <- if (label!=assays[1]) feature_odds(q,q$cat=="Promoter",adjust) else
            if (adjust) adjusted else unadjusted
    fits[[id]] <- fit
    terms[[id]] <- summarize_ratio(fit,label,formula)
  }
  # For an even number of peaks these two medians need not coincide.
  # The historical summary took the median on the logarithmic scale.
  for (direction in c(reference,change)) {
    w <- q$peak_width[q$cls==direction]
    widths[[paste(label,direction)]] <- data.frame(label,cls=direction,N=length(w),
      est=10^median(log10(w)),median_bp=median(w))
  }
}
results <- do.call(rbind,terms)
medians <- do.call(rbind,widths)
print(results[,c("label","quantity","est","lo","hi")],row.names=FALSE)
print(medians)
saveRDS(fits,file.path(table_dir,"workbook_models.rds"))
write_precise(results,file.path(table_dir,"workbook_odds.tsv"))
write_precise(medians,file.path(table_dir,"width_medians.tsv"))
cat("Saved",length(fits),"workbook promoter models and two median conventions in",table_dir,"\n")
