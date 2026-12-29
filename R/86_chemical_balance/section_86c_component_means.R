# 86_chemical_balance/section_86c_component_means.R
# Can a small mean change conceal large repeatable effects in opposite directions?
# Unit: one gene or peak, then its group mean with every chromosome deletion.
# Inputs: 86a changes, 86b ordered groups and original denominators.
# Outputs: 86_chemical_balance/tables/{composition.tsv,initial_composition.tsv,
#          omissions.rds,cross_products_example.tsv}
# Working directory: research/R
# Rscript 86_chemical_balance/section_86c_component_means.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/interval_groups.R")
counts <- read.delim(file.path(chemistry_tables,"denominators.tsv"))
members <- readRDS(file.path(chemistry_tables,"groups.rds"))
data <- list(genes=read_chemistry("genes"),peaks=read_chemistry("peaks"))
data.table::setDTthreads(1L)

# 1. Compare independently measured batches. Multiplying the amount
# term by itself across batches estimates its repeatable contribution
# on a squared-point scale. The mixed product must be kept too.
example <- data$genes[match(head(members[["genes long_clear"]]),data$genes$row_id), ]
batch1 <- observed_changes(example,c(0L,2L))
batch2 <- observed_changes(example,c(1L,3L))
products <- cross_measurements(example,c(0L,2L),c(1L,3L))
trace <- data.frame(gene_id=example$gene_id,amount1=batch1$amount,amount2=batch2$amount,
      composition1=batch1$composition,composition2=batch2$composition,
      squared_amount=products$sq_amount,squared_composition=products$sq_composition,
      cross=products$cross,squared_M=products$sq_M)
print(trace)
write_precise(trace,file.path(chemistry_tables,"cross_products_example.tsv"))

# 2. Give every interval one vote. Remove entire chromosomes with
# fixed selection and labels. Only ordinary changes have four
# individual pool contrasts, since products require both batches.
rows <- omitted <- list()
for (i in seq_len(nrow(counts))) {
  group <- counts[i, ]
  key <- paste(group$unit,group$group)
  all <- data[[group$unit]]
  d <- all[match(members[[key]],all$row_id), ]
  stopifnot(all(d$defined),nrow(d)==group$n,!anyDuplicated(d$row_id))
  estimates <- group_means(d)
  omitted[[key]] <- estimates
  mu <- estimates[1, ]
  leave <- estimates[-1, ]
  half <- 2.100922*sqrt(18*colMeans(sweep(leave,2L,colMeans(leave))^2))
  single <- matrix(NA_real_,ncol(estimates),4L,dimnames=list(names(mu),pool_labels))
  for (term in components) single[term, ] <- colMeans(d[paste0(term,0:3)])
  rows[[key]] <- data.frame(unit=group$unit,group=group$group,before=group$before,n=nrow(d),
                 metric=names(mu),mean=mu,genome_lo=mu-half,genome_hi=mu+half,single,row.names=NULL)
}
results <- bind_rows(rows)
print(results %>% filter(metric %in% c("amount","composition","sq_amount","sq_composition","cross")) %>%
      select(unit,group,metric,mean) %>% tidyr::pivot_wider(names_from=metric,values_from=mean))

# 3. Record the earlier denominator without changing contributions,
# weights, uncertainty or any of the estimates.
prior <- results
id <- match(paste(results$unit,results$group),paste(counts$unit,counts$group))
prior$before <- counts$original_before[id]
print(distinct(results[prior$before!=results$before,c("unit","group","before","n")]))
write_precise(results,file.path(chemistry_tables,"composition.tsv"))
write_precise(prior,file.path(chemistry_tables,"initial_composition.tsv"))
saveRDS(omitted,file.path(chemistry_tables,"omissions.rds"))
cat(nrow(results),"estimates saved in",chemistry_tables,"\n")
