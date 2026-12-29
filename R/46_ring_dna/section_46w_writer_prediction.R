# 46_ring_dna/section_46w_writer_prediction.R
# Does RING1B improve prediction of DNA after accounting for H2AK119ub?
# Unit: a tested summit on a chromosome excluded from model training.
# Inputs: 46v panel and assignment table with 401 bp core DNA.
# Outputs: 46_ring_dna/tables/continuous_tree_{scores,slopes}.tsv.gz,
# tree_members.rds and tree_residual.rds
# Working directory: research/R
# Rscript 46_ring_dna/section_46w_writer_prediction.R

suppressPackageStartupMessages(library(dplyr))
source("46_ring_dna/continuous_models.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
x <- readRDS(file.path(tables,"continuous_panel.rds"))
jobs <- read.delim(file.path(tables,"continuous_designs.tsv")) %>% filter(tree)
groups <- continuous_groups(x)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")

# 1. Trace the first design. Control half 1 supplies predictors.
# Half 2 supplies changes. The models for central DNA and the two
# chromatin changes share the training rows but have separate targets.
variables <- continuous_variables("baseline","all",1L,FALSE)
print(variables)
eligible <- groups$RING & complete.cases(x[unlist(variables)])
print(table(fold=x$fold[eligible]))
print(head(x[eligible,c("chrom","center",variables$marker,variables$y[1])]))

# 2. Use the same 110-round histogram booster for all held-out folds.
# A positive gain_R is an increase in test R² when both markers enter
# rather than H2AK119ub alone. Slopes are points per unit log2 signal.
estimate <- function(j) continuous_estimates(x,groups[[jobs$panel[j]]],jobs[j, ],"tree")
results <- parallel::mclapply(seq_len(nrow(jobs)),estimate,mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(jobs[bad, ]);stop(results[[bad[1]]])}
slopes <- bind_rows(lapply(results,"[[","slopes"))
scores <- bind_rows(lapply(results,"[[","scores"))
residuals <- bind_rows(lapply(results,"[[","residuals"))
print(filter(slopes,panel=="RING",stage=="baseline",source=="all",outcome=="total") %>%
        select(covariate,evaluate,n,b,lo,hi))
print(filter(scores,source=="all") %>% group_by(panel,stage) %>%
       summarise(across(c(state,state_UR,gain_R,gain_U),mean),.groups="drop"))
write_precise(slopes,file.path(tables,"continuous_tree_slopes.tsv.gz"))
write_precise(scores,file.path(tables,"continuous_tree_scores.tsv.gz"))
saveRDS(list(jobs=jobs,index=lapply(results,"[[","indices")),file.path(tables,"tree_members.rds"))
saveRDS(residuals,file.path(tables,"tree_residual.rds"))
cat(nrow(slopes),"slopes,",nrow(residuals),"residual rows in",tables,"\n")
