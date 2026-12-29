# 19_long_genes/section_19l_separate_batches.R
# Does higher normal H3K27ac distinguish genes starting with similar DNA composition?
# Unit    A disjoint low/high H3K27ac gene pair in a held-out batch
# Inputs  19e gene profiles, 19j primary prediction cohort, 19k RefSeq matches
# Outputs 19_long_genes/tables/lab100_{reference_genes,reference_correlations,baseline_pair*}
# From research/R in mariner_env run   Rscript 19_long_genes/section_19l_separate_batches.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/forecast_models.R")
out <- "19_long_genes/tables"
pd <- reticulate::import("pandas",convert = FALSE)
solver <- reticulate::import("scipy.optimize",convert = FALSE)
read_table <- function(name) reticulate::py_to_r(pd$read_table(file.path(out,name)))
prediction <- read_long(file.path(out,"lab100_forecast_mean_ridge_prediction.tsv.gz"))
normal <- read_table("mellen_matched.tsv.gz")
selected <- read_table("lab100_genes.tsv.gz") %>% filter(gid %in% prediction$gid)
stopifnot(identical(selected$gid,prediction$gid),all(selected$main & selected$panel == "other"))
data <- left_join(selected,select(normal,gid,refseq,m_ref,h_ref,sum_ref,frac_ref,binding_ref,rna_ref,jaccard,
                                   MeCP2_effect,MeCP2_wt,MeCP2_null),by = "gid",relationship = "one-to-one")
# Re-read the same ten significant digits as the historical text boundary.
# This preserves the assignment of near-equal distances in the solver.
intervals <- readRDS(file.path(out,"intervals_unrounded.rds"))
for (key in names(intervals)[vapply(intervals,is.double,logical(1))]) {
  intervals[[key]] <- sprintf("%.10g",intervals[[key]])
}
text <- capture.output(write.table(intervals,quote = FALSE,sep = "\t",row.names = FALSE))
io <- reticulate::import("io",convert = FALSE)
intervals <- reticulate::py_to_r(pd$read_table(io$StringIO(paste(text,collapse = "\n"))))
intervals <- intervals[match(data$gid,intervals$gid), ]
samples <- readRDS("01_measurements/tables/library_qc.rds") %>% as.data.frame() %>% filter(stage == "adult")

# 19l.1  Within each batch a female and a male control supply baseline DNA
# Average the two library-specific share values within a batch.
for (b in 1:2) {
  m <- filter(samples,batch == b)
  stopifnot(all(table(m$condition,m$sex) == 1L))
  for (condition in c("control","mutant")) {
    labels <- m$sample_id[m$condition == condition]
    prefix <- paste0("b",b,if (condition == "control") "_wt_" else "_mut_")
    mc <- 100*as.matrix(intervals[paste0(labels,"_mc")])
    hmc <- 100*as.matrix(intervals[paste0(labels,"_hmc")])
    values <- list(mc = mc,hmc = hmc,total = mc+hmc,share = 100*hmc/(mc+hmc))
    for (name in names(values)) {
      stopifnot(all(is.finite(values[[name]])))
      data[[paste0(prefix,name)]] <- rowMeans(values[[name]])
    }
  }
  for (key in outcomes) data[[paste0("b",b,"_response_",key)]] <-
    data[[paste0("b",b,"_mut_",key)]]-data[[paste0("b",b,"_wt_",key)]]
}
for (key in outcomes) {
  pooled_change <- (data[[paste0("b1_response_",key)]]+data[[paste0("b2_response_",key)]])/2
  stopifnot(max(abs(data[[paste0("adult_",key,"_diff")]]-pooled_change)) < 1e-7)
}
keep <- c("gid","refseq","d14_signal","h_ref","m_ref","sum_ref","frac_ref",grep("^b[12]_",names(data),value = TRUE))
write_long(data[keep],file.path(out,"lab100_reference_genes.tsv.gz"),digits = 10L)
saveRDS(data,file.path(out,"baseline_inputs.rds"))

# 19l.2  Compare normal predictors on pair-specific finite rows
# These retrospective associations motivated the balance tests below.
features <- c("log_length","density","common_fraction","normal_ex","P14_ex","P7_ex","adult_GC_defined_specificity",
   "d8_enh","d14_enh","d8_gene","d14_gene","d4_signal","d8_signal","d14_signal","wt_brd_signal","enh_touch",
   "normal_ac","normal_hic","early_exons_diff","early_exons_mean","early_hmc_diff","early_total_diff",
   "early_share_diff","early_PC1_diff","early_ub_diff","early_me3_diff","early_ac_diff","h_ref","sum_ref","frac_ref",
   "binding_ref","rna_ref","adult_exons_diff","adult_ub_diff","adult_PC1_diff","adult_ac_diff")
targets <- c(paste0("adult_",outcomes,"_diff"),"adult_exons_diff","adult_ub_diff","adult_PC1_diff","adult_ac_diff",
             "adult_enh_diff","adult_hmc_base","adult_total_base","adult_share_base","adult_exons_base")
correlations <- list()
for (y in targets) for (x in setdiff(features,y)) {
  take <- is.finite(data[[x]]) & is.finite(data[[y]])
  a <- as.numeric(data[[x]][take])
  b <- data[[y]][take]
  correlations[[length(correlations)+1L]] <- data.frame(outcome = y,feature = x,n = sum(take),
                           rho = cor(a,b,method = "spearman"),r = cor(a,b))
}
print(filter(bind_rows(correlations),outcome == "adult_share_diff",feature == "d14_signal"))
write_long(bind_rows(correlations),file.path(out,"lab100_reference_correlations.tsv"))

# 19l.3  Choose pairs on the opposite batch's control DNA
# Set an infeasible pair's cost higher than rearranging all feasible pairs.
# The resulting linear assignment first maximizes support, then minimizes
# squared differences scaled by their allowed widths.
choose_pairs <- function(b,tail,caliper,sequence) {
  control <- paste0("b",3L-b,"_wt_",c("mc","hmc"))
  check <- paste0("b",b,"_wt_",c("mc","hmc"))
  response <- paste0("b",b,"_response_",outcomes)
  ac <- data$d14_signal
  low <- which(ac <= quantile(ac,tail))
  high <- which(ac > quantile(ac,1-tail))
  stopifnot(!length(intersect(low,high)))
  distance <- function(field,limit) abs(outer(data[[field]][low],data[[field]][high],"-"))/limit
  a <- distance(control[1],caliper)
  b_distance <- distance(control[2],caliper)
  feasible <- a <= 1 & b_distance <= 1
  cost <- a^2+b_distance^2
  if (sequence) {
    size <- distance("log_length",1)
    density <- distance("density",2.5)
    feasible <- feasible & size <= 1 & density <= 1
    cost <- cost+(size^2+density^2)
  }
  cost[!feasible] <- 10*nrow(data)
  assignment <- solver$linear_sum_assignment(cost)
  i <- as.integer(reticulate::py_to_r(assignment[[0L]]))+1L
  j <- as.integer(reticulate::py_to_r(assignment[[1L]]))+1L
  valid <- feasible[cbind(i,j)]
  left <- low[i[valid]]
  right <- high[j[valid]]
  stopifnot(!anyDuplicated(c(left,right)))
  result <- data.frame(batch = b,tail,caliper,sequence,low = data$gid[left],high = data$gid[right],
    delta_ac = ac[right]-ac[left],delta_cg_density = data$density[right]-data$density[left],
    delta_length = data$log_length[right]-data$log_length[left])
  for (label in c("select","check","effect")) {
    keys <- switch(label,select = control,check = check,effect = response)
    terms <- if (label == "effect") outcomes else c("mc","hmc")
    result[paste0(label,"_",terms)] <- data[right,keys]-data[left,keys]
  }
  stopifnot(all(abs(result$select_mc) <= caliper & abs(result$select_hmc) <= caliper))
  result
}

# 19l.4  Preserve the failed extreme-quartile threshold
# Nine supported pairs in the first comparison failed the original >10
# criterion. Keep all cuts with an explicit flag for insufficient support.
settings <- data.frame(tail = c(.25,.25,.25,.4,.4,.5,.5),caliper = c(.75,1.5,1.5,.75,.75,.75,.75),
                       sequence = c(FALSE,FALSE,TRUE,FALSE,TRUE,FALSE,TRUE))
pairs <- bind_rows(lapply(1:2,function(b) {
  bind_rows(lapply(seq_len(nrow(settings)),function(i) choose_pairs(b,settings$tail[i],settings$caliper[i],settings$sequence[i])))
}))
summary <- pairs %>% group_by(batch,tail,caliper,sequence) %>%
  summarise(prop_hmc_negative = mean(effect_hmc < 0),across(delta_ac:effect_hmc,mean),n = n(),.groups = "drop") %>%
  mutate(poor_support = n <= 10L)
print(select(summary,batch,tail,caliper,sequence,n,effect_mc,effect_hmc,poor_support))
write_long(pairs,file.path(out,"lab100_baseline_pair_ids.tsv.gz"))
write_long(summary,file.path(out,"lab100_baseline_pairs.tsv"))
