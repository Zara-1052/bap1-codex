# 79_same_sites/section_79d_call_influence.R
# How much can one uncertain call contribute to the reported strand result?
# Unit: a genomic CpG strand and adult library, combining repeated selections.
# Inputs: 79a screen and coverage data, 56a sampled panel, 58c counts.
# Outputs: 79_same_sites/tables/{influence.rds,influence_support.tsv}
# Working directory: research/R
# Rscript 79_same_sites/section_79d_call_influence.R

suppressPackageStartupMessages(library(dplyr))
source("79_same_sites/linked_sites.R")
sites <- same_panel()
pools <- evoc_pools()
panel <- evoc_panel()
counts <- evoc_arrays()
jobs <- chemical_assignments()
rules <- c("each1","all1","all3")
adult <- pools$sample_id[pools$stage=="adult"]
x <- cbind(constant=1,as.matrix(sites[same_scores]))
depth <- counts[, ,3, ]+counts[, ,4, ]
minimum <- pmin(depth[,1, ],depth[,2, ])
stopifnot(identical(colnames(minimum),pools$sample_id))

# 1. Regress A on all the other sequence terms. Only the perpendicular
# component can affect the partial A slope. Scale it so a unit A response
# gives one and all the other predictors give zero.
slope_influence <- function(z) {
  fit <- lm.fit(z[,-2],z[,2])
  residual <- fit$residuals
  w <- residual/sum(residual^2)
  stopifnot(fit$rank==6L,max(abs(drop(crossprod(z,w))-as.numeric(1:7==2)))<1e-10)
  w
}
first <- jobs[["11F"]]
id <- first$test[3]
i <- which(panel$tail & panel$gain11 & minimum[,id]>=1)
a <- slope_influence(x[i, ])
y <- 100*counts[i, ,3,id]/depth[i, ,id]
gap <- y[,1]-y[,2]
print(c(projected=sum(a*gap),direct=lm.fit(x[i, ],gap)$coefficients["A"]))
print(head(data.frame(sites[i,c("chrom","pos0","A")],coefficient=a,difference=gap)))

# 2. Repeated screens can reuse the same call. Combine the genotype
# sign and assignment fraction before allowing unknown calls to vary.
# The stored coefficient multiplies the plus-minus difference, so the
# minus strand has the opposite influence on the final estimate.
influence <- diagnostics <- list()
for (rule in rules) for (label in c("A","strong")) {
  if (label=="strong" && rule=="each1") next
  weights <- matrix(0,nrow(panel),length(adult),dimnames=list(NULL,adult))
  for (job in jobs) {
    selected <- panel$tail & panel[[paste0("gain",job$screen)]]
    if (label=="strong") selected <- selected & abs(sites$A)>=2
    for (j in job$test[3:4]) {
      sample <- pools$sample_id[j]
      support <- if (rule=="each1") minimum[,j] else sites$evoC_depth
      take <- which(selected & support>=if (rule=="all3") 3L else 1L)
      coefficient <- if (label=="A") slope_influence(x[take, ]) else sign(sites$A[take])/length(take)
      direction <- if (pools$condition[j]=="mutant") 1 else -1
      weights[take,sample] <- weights[take,sample]+direction*coefficient/length(jobs)
    }
  }
  key <- paste(rule,label)
  influence[[key]] <- weights
  diagnostics[[key]] <- data.frame(rule,label,sample=adult,sites=colSums(weights!=0),
       signed_sum=colSums(weights),absolute_sum=colSums(abs(weights)),largest=apply(abs(weights),2,max))
}
summary <- bind_rows(diagnostics)
print(summary %>% group_by(rule,label) %>% summarise(uses=sum(sites),maximum=max(largest),.groups="drop"))
saveRDS(influence,file.path(same_tables,"influence.rds"))
write_precise(summary,file.path(same_tables,"influence_support.tsv"))
cat(sum(summary$sites),"nonzero library and site influences in",same_tables,"\n")
