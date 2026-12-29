# 29_coding/section_29c27_sex_validation.R
# Do positions identified in one sex show the same K36 ordering and me3 change in the other?
# Unit    a within-gene pair selected and balanced under one sample omission or sex partition
# Inputs  29c15 individual measurement arrays and 29c26 orientation helpers
# Outputs 29_coding/tables/within_labels_{support,effects,libraries,weights}.tsv with compressed per-sample data
# From research/R in mariner_env run
# Rscript 29_coding/section_29c27_sex_validation.R

library(data.table)
setDTthreads(1L)
source("29_coding/weighted_orientation.R")
out <- study_tables
profiles <- load_blocks("map30")
d <- profiles$blocks
z <- profiles$logs$k36
changes <- z[,7:12]-z[,1:6]
draws <- chromosome_draws(d$chrom)
stopifnot(identical(profiles$samples$k36$sex,rep(c(rep("M",3),rep("F",3)),2)))

# 29c27.1  Drop the fourth pair from selection and validation ----
# Assign a male and female pair to each role, leaving one male
# control as an independent baseline. All 3! × 2! roles are retained.
male <- CJ(decide=1:3,check=1:3,baseline=1:3)[decide!=check & decide!=baseline & check!=baseline]
female <- CJ(decide=5:6,check=5:6)[decide!=check]
designs <- list()
for (i in seq_len(nrow(male))) for (j in seq_len(nrow(female))) {
  designs[[length(designs)+1L]] <- list(type="drop4",split=length(designs),
        select=c(male$decide[i],female$decide[j]),verify=c(male$check[i],female$check[j]),
        baseline=z[,male$baseline[i]])
}
# The independent sex tests use a pooled baseline invariant to
# relabelling. When pair 4 is omitted, remove it from that baseline too.
both <- rowMeans(z)
five <- rowMeans(z[,c(1:3,5:6,7:9,11:12)])
designs <- c(designs,list(
  list(type="male",split=0L,select=1:3,verify=4:6,baseline=both),
  list(type="female",split=0L,select=4:6,verify=1:3,baseline=both),
  list(type="male_to_female_drop4",split=0L,select=1:3,verify=5:6,baseline=five),
  list(type="female_drop4_to_male",split=0L,select=5:6,verify=1:3,baseline=five)))

# 29c27.2  Evaluate the ordering on the unused library pairs ----
tests <- weights <- list()
for (i in seq_along(designs)) {
  plan <- designs[[i]]
  estimate <- rowMeans(changes[,plan$select,drop=FALSE])
  validation <- rowMeans(changes[,plan$verify,drop=FALSE])
  result <- choose_internal(d,estimate,plan$baseline)
  w <- result$weights
  tests[[i]] <- cbind(data.table(type=plan$type,split=plan$split,
                  validation=sum((w[,1L]-w[,2L])*validation)),result$info)
  weights[[i]] <- w
}
support <- rbindlist(tests)
print(support[,.(training=mean(training),validation=mean(validation),min_ess=min(ess)),by=type])
write_precise(support,file.path(out,"within_labels_support.tsv"))

# 29c27.3  Average the block masses before measuring unrelated assays ----
# The omitted-pair comparison gives every one of twelve assignments
# an equal weight. Each sex comparison supplies just one assignment.
effects <- libraries <- levels <- list()
readouts <- setdiff(names(profiles$signal),"k36")
for (label in unique(support$type)) {
  selected <- weights[support$type==label]
  w <- Reduce("+",selected)/length(selected)
  stopifnot(max(abs(colSums(w)-1))<1e-9)
  tag <- data.table(nomination=label,baseline="none")
  test <- assess_weights(profiles,w,tag,readouts,draws)
  effects[[label]] <- test$effects
  libraries[[label]] <- test$samples
  levels[[label]] <- arm_table(d,w)[,nomination:=label]
}
outcomes <- rbindlist(effects)
print(outcomes[measure=="ratio" & readout=="adult",.(nomination,estimate,low,high,chr_low,chr_high)])
write_precise(outcomes,file.path(out,"within_labels_effects.tsv"))
write_precise(rbindlist(libraries),file.path(out,"within_labels_libraries.tsv.gz"))
write_precise(rbindlist(levels),file.path(out,"within_labels_weights.tsv.gz"))
cat("Saved omission and cross-sex contrasts in",out,"\n")
