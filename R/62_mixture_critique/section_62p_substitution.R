# 62_mixture_critique/section_62p_substitution.R
# If early DNA replaces just enough adult signal to fit A, what does it predict in B?
# Unit    A shared substitution fraction per assignment and chromosome resample.
# Inputs  62l chromosome summaries on the common seven-class plus two-age grid.
# Outputs 62_mixture_critique/tables/substitution.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62p_substitution.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
data <- model_table("laas_chromosome_sums_model.tsv.gz")
primary <- subset(data,mature==7 & !additional & coverage=="five")
primary$windows <- primary$n
draws <- readRDS(file.path(out,"draws.rds"))
columns <- c("ctrl","mut","Granule","P7","P21","P12")

# 1. Recreate each panel and chromosome draw, including the mean of the
# four overlapping screens. The adult change is mutant minus control.
results <- list()
for (pct in c(100,10)) {
  members <- list()
  for (code in screens) for (arm in c("A","B")) {
    i <- primary$pct==pct & primary$screen==code & primary$arm==arm
    members[[code]][[arm]] <- aggregate_draws(primary[i,],columns,draws)
  }
  mean_arm <- function(arm) Reduce("+",lapply(members,"[[",arm))/length(members)
  members$mean <- list(A=mean_arm("A"),B=mean_arm("B"))
  for (code in names(members)) {
    a <- members[[code]]$A
    b <- members[[code]]$B
    delta_A <- a[,"mut"]-a[,"ctrl"]
    delta_B <- b[,"mut"]-b[,"ctrl"]

    # 2. Solve on A only. The same fraction in B is a prediction.
    # Values above one are extrapolations and stay in the resampled range.
    for (base in c("Granule","ctrl")) for (stage in c("P7","P21","P12")) {
      exchange_A <- a[,stage]-a[,base]
      exchange_B <- b[,stage]-b[,base]
      stopifnot(max(exchange_A,exchange_B)<0)
      f <- delta_A/exchange_A
      prediction <- f*exchange_B
      values <- cbind(observed_A=delta_A,observed_B=delta_B,exchange_A=exchange_A,exchange_B=exchange_B,
        replacement_to_fit_A=f,predicted_B=prediction,shortfall_B=delta_B-prediction)
      ci <- t(apply(values,2,interval))
      results[[length(results)+1L]] <- data.frame(pct=pct,screen=code,base=base,stage=stage,term=colnames(values),
        value=values[1,],lower=ci[,1],upper=ci[,2],draws_f_above_1=sum(f[-1L]>1),row.names=NULL)
    }
  }
}
report <- do.call(rbind,results)
print(subset(report,pct==100 & screen=="mean" & base=="Granule" & stage=="P7"))
write_precise(report,file.path(out,"substitution.tsv"))
cat(nrow(report),"replacement quantities saved to",out,"\n")
