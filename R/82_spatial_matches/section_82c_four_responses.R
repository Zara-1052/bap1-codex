# 82_spatial_matches/section_82c_four_responses.R
# Which sites contribute to the comparison when we balance all four groups at once?
# Unit: one control acetylation peak selected on the first legal date assignment.
# Inputs: 82b first control design. No genotype DNA response enters the fit.
# Outputs: 82_spatial_matches/tables/first_{weights,means,support}.tsv
# Working directory: research/R
# Rscript 82_spatial_matches/section_82c_four_responses.R

suppressPackageStartupMessages(library(dplyr))
source("82_spatial_matches/entropy_balance.R")
source("shared/precision.R")
tables <- "82_spatial_matches/tables"
ridge <- .003
peaks <- read.delim(file.path(tables,"first_model.tsv.gz"),check.names=FALSE)
x <- peaks[setdiff(names(peaks),c("row","group"))]

# 1. A single group with few counterparts can limit the comparison.
# Inspect the control core and neighboring DNA totals before matching.
print(peaks %>% group_by(group) %>% summarise(n=n(),core=mean(coreaT),
                  mid=mean(midaT),outer=mean(outeraT),control_ac=mean(full_ac)))

# 2. Compare each group with the same target. The positive ridge
# permits a residual gap. Report that gap on the standardized scale
# and the effective number of equally contributing sites per group.
fit <- balance_arms(x,peaks$group,ridge)
weights <- data.frame(peaks[c("row","group")],weight=fit$weight)
support <- weights %>% group_by(group) %>% summarise(n=n(),mass=sum(weight),
             effective=1/sum(weight^2),maximum=max(weight),.groups="drop")
print(support)
cat("Iterations",fit$iterations,"gradient",fit$gradient,"\n")
print(head(arrange(weights,desc(weight))))
before <- t(vapply(rownames(fit$means),function(arm)
  colMeans(fit$standardized[peaks$group==arm, ,drop=FALSE]),numeric(ncol(x))))
colnames(before) <- names(x)
means <- data.frame(term=names(x),gap_before=apply(before,2,function(v) diff(range(v))),
       gap_after=fit$gap,t(fit$means),row.names=NULL)
print(head(arrange(means,desc(gap_after))))
write_precise(weights,file.path(tables,"first_weights.tsv"))
write_precise(means,file.path(tables,"first_means.tsv"))
write_precise(support,file.path(tables,"first_support.tsv"))
cat("Saved weights and balance for",nrow(means),"covariates in",tables,"\n")
