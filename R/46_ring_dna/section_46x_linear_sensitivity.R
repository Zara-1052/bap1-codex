# 46_ring_dna/section_46x_linear_sensitivity.R
# Do the slopes survive alternative activity sets, assays and adjustment choices?
# Unit: tested summit and out-of-chromosome prediction with one control assignment.
# Inputs: all 46v designs and the linked RNA, DNA and chromatin measurements.
# Outputs: 46_ring_dna/tables/continuous_linear_{scores,slopes}.tsv.gz and linear_members.rds
# Working directory: research/R
# Rscript 46_ring_dna/section_46x_linear_sensitivity.R

suppressPackageStartupMessages(library(dplyr))
source("46_ring_dna/continuous_models.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
x <- readRDS(file.path(tables,"continuous_panel.rds"))
jobs <- read.delim(file.path(tables,"continuous_designs.tsv"))
groups <- continuous_groups(x)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Check the one-outcome fit that previously stopped. The original
# regressor dropped its single column. Keep the row by outcome matrix
# to assign values back to the correct held-out rows.
vars <- continuous_variables("early","all",1L,FALSE)
i <- which(groups$RING & complete.cases(x[unlist(vars)]))
training <- x$fold[i]!=0L
values <- as.matrix(x[i,c(vars$x,vars$marker[1])])
target <- as.matrix(x[i,vars$y[1],drop=FALSE])
prediction <- ridge_fold(values,target,training)
print(list(one_response=dim(prediction),training=sum(training),test=sum(!training)))
stopifnot(ncol(prediction)==1L,nrow(prediction)==sum(!training))

# 2. Keep the nearest-gene comparisons separate from the regional
# adjustment. Compare the earlier RING pair, MAPQ 30, deduplication,
# plotted tracks and disjoint replicate choices using the same outcomes.
estimate <- function(j) continuous_estimates(x,groups[[jobs$panel[j]]],jobs[j, ],"linear")
results <- parallel::mclapply(seq_len(nrow(jobs)),estimate,mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(jobs[bad, ]);stop(results[[bad[1]]])}
slopes <- bind_rows(lapply(results,"[[","slopes"))
scores <- bind_rows(lapply(results,"[[","scores"))
print(filter(slopes,panel=="RING",stage=="baseline",outcome=="total",covariate=="ring") %>%
      select(source,evaluate,b,lo,hi))
write_precise(slopes,file.path(tables,"continuous_linear_slopes.tsv.gz"))
write_precise(scores,file.path(tables,"continuous_linear_scores.tsv.gz"))
saveRDS(list(jobs=jobs,index=lapply(results,"[[","indices")),file.path(tables,"linear_members.rds"))
cat(nrow(slopes),"slopes,",nrow(scores),"direct predictions in",tables,"\n")
