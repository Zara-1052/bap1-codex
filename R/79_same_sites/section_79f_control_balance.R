# 79_same_sites/section_79f_control_balance.R
# Can similar control means hide different distributions of modified DNA?
# Unit: an entire 500 bp window in one of eight calibration assignments.
# Inputs: 79a window percentages, 55a2 predictions, 55b estimates, 55b2 weights.
# Outputs: 79_same_sites/tables/{balance,recount,window_means}.tsv, distribution_example.tsv.gz
# Working directory: research/R
# Rscript 79_same_sites/section_79f_control_balance.R

suppressPackageStartupMessages(library(dplyr))
source("79_same_sites/linked_sites.R")
source("79_same_sites/control_distributions.R")
grid <- read_grid()
weights <- control_weights()
jobs <- chemical_assignments()
dna <- same_dna()
specifications <- c(core="calibrated",common="full")
predictions <- "55_regulatory/ordered"
earlier <- data.table::fread("55_regulatory/tables/gain_quadratic_main_assignments.tsv.gz",
                               data.table=FALSE,nThread=1)
controls <- unlist(lapply(c("total","mc","hmc"),function(name)
           paste(name,c("P12_ctrl","adult_ctrl","normal"),sep="_")))

# 1. Look at the distribution of held-out adult control total under
# one match. Where is the largest difference in cumulative weight?
example <- filter(weights,early==1,adult==1,test_sex=="F",mode=="core",model=="calibrated")
outcomes <- window_outcomes(dna,example$site+1L,jobs[["11F"]])
one <- compare_distributions(outcomes[,"total_adult_ctrl"],example$weight,example$case)
print(one$stats)
print(one$curve[which.max(abs(one$curve$gap)), ])
write_precise(one$curve,file.path(same_tables,"distribution_example.tsv.gz"))

# 2. Test the prediction bins and held-out measurements separately.
# Similar model predictions cannot guarantee similar outcomes on the
# other control pools. Report the full genotype response on those sites.
summaries <- tests <- measures <- list()
for (job in jobs) for (name in names(specifications)) {
  id <- data.frame(mode=name,model=specifications[[name]],early=job$early,adult=job$adult,test_sex=job$sex)
  label <- paste(job$screen,job$sex,name)
  take <- function(d) d[d$early==job$early & d$adult==job$adult & d$test_sex==job$sex &
                                     d$mode==name & d$model==specifications[[name]], ]
  w <- take(weights)
  held <- take(earlier)
  i <- w$site+1L
  stopifnot(!anyDuplicated(w$site),all(w$weight>0),all(grid$flag_both[i]==w$case),
            all(grid$flag_ac_loss[i]!=w$case),setequal(held$arm,c("case","other","difference")))
  bins <- check_prediction_bins(w,dna[i,c("chrom","start")],job,predictions)
  y <- window_outcomes(dna,i,job)
  for (field in controls) {
    comparison <- compare_distributions(y[,field],w$weight,w$case)
    summaries[[paste(label,field)]] <- data.frame(id,endpoint=field,comparison$stats)
  }
  kr <- colSums(y[w$case, ]*w$weight[w$case])
  ac <- colSums(y[!w$case, ]*w$weight[!w$case])
  calculated <- rbind(case=kr,other=ac,difference=kr-ac)
  measures[[label]] <- data.frame(id,arm=rownames(calculated),calculated,row.names=NULL)
  # The earlier study tabulated means to 11 significant digits. Recreate
  # that interface from 55b. The direct measurements remain full precision.
  result <- as.matrix(held[match(rownames(calculated),held$arm),colnames(calculated)])
  rounded <- matrix(as.numeric(sprintf("%.11g",result)),nrow=3L)
  delta <- max(abs(calculated-rounded))
  if (delta>=1e-7) stop(label," prior and recomputed means differ by ",delta)
  tests[[label]] <- data.frame(id,bins,max_discrepancy=delta,adult_KR=unname(kr["total_adult"]),
      adult_Ac=unname(ac["total_adult"]),difference=unname(kr["total_adult"]-ac["total_adult"]))
}

# 3. A common monotone mapping of the control level to a number between
# 0 and 100 can separate the arms by at most 100 times their CDF gap.
# This does not constrain a response that also depends on other features.
balance <- bind_rows(summaries)
recount <- bind_rows(tests)
primary <- filter(balance,mode=="core",endpoint=="total_adult_ctrl")
control_delta <- mean(primary$KR_mean-primary$Ac_mean)
effect <- mean(recount$difference[recount$mode=="core"])
print(c(control=control_delta,monotone_limit=100*mean(primary$max_cdf_distance),
        mutant=control_delta+effect))
print(recount)
write_precise(balance,file.path(same_tables,"balance.tsv"))
write_precise(recount,file.path(same_tables,"recount.tsv"))
write_precise(bind_rows(measures),file.path(same_tables,"window_means.tsv"))
cat(nrow(balance),"held control distributions in",same_tables,"\n")
