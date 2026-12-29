# 56_strand_audit/section_56sa12_context_and_bias.R
# Does the strand signal follow base composition or reproducible coverage differences?
# Unit: a change in the A slope under a weighted, uniform or chromosome-held-out adjustment.
# Inputs: 56sa04 gain and stable totals, 56sa05 motif specifications.
# Outputs: tables/context.tsv, bias_correlations.tsv, coverage_profiles.tsv, projection_checks.tsv,
#          historical/unweighted_context.tsv, weighted_context.tsv and context_changes.tsv.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa12_context_and_bias.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/strand_bias.R")
motifs <- readRDS(file.path(strand_tables,"motif_design.rds"))
data <- load_groups()
odd <- (1:19)%%2==1L

# 1. Decompose the A score once on a uniform word distribution.
# Later compare with the decomposition for each actual support.
nuisance <- cbind(intercept=1,motifs$x[,c("B","TM","D1")])
x <- cbind(nuisance,motifs$positions)
a <- motifs$x[,"A"]
beta <- qr.coef(qr(x),a)
base <- as.vector(motifs$positions%*%tail(beta,9))
residual <- a-as.vector(x%*%beta)
uniform <- cbind(nuisance,base,residual)
stopifnot(max(abs(crossprod(x,residual)))<1e-8)
write_precise(data.frame(word=motifs$words,A=a,base,residual,remaining=a-base-residual),
              file.path(strand_tables,"uniform_decomposition.tsv"))

# 2. The earlier diagnostic used parity of array positions 0–18.
# Display both that version and the parity of the chromosome numbers.
# This is a label change only. The opposed training sets are the same.
profiles <- diag <- list()
for (pair in 1:2) {
  stable <- data[[paste0(pair,"_stable")]]
  yes <- stable_profiles(stable,odd,motifs)
  no <- stable_profiles(stable,!odd,motifs)
  for (scope in colnames(yes)) {
    profiles[[length(profiles)+1L]] <- data.frame(pair,scope,word=motifs$words,A=a,
                 odd_chromosomes=yes[,scope],even_chromosomes=no[,scope])
    diag[[length(diag)+1L]] <- data.frame(pair,scope,agreement=cor(yes[,scope],no[,scope]),
         A_even=cor(a,yes[,scope]),A_odd=cor(a,no[,scope]))
  }
}
diagnostics <- bind_rows(diag)
labels <- diagnostics %>% transmute(pair,scope,agreement,
             A_chr_odd=A_even,A_chr_even=A_odd,index_even_minus_chr_even=A_even-A_odd)
print(labels)
write_precise(bind_rows(profiles),file.path(strand_tables,"coverage_profiles.tsv"))
write_precise(diagnostics,file.path(strand_tables,"bias_correlations.tsv"))
write_precise(labels,file.path(strand_tables,"chromosome_correlations.tsv"))

# 3. The erroneous projection used A instead of w*A on the right
# side of a weighted fit. Recreate this result separately and test
# both orthogonality and equivalence to direct adjustment for bases.
fits <- early <- checks <- list()
for (pair in 1:2) {
  gain <- data[[paste0(pair,"_gain")]]
  stable <- data[[paste0(pair,"_stable")]]
  for (kind in c("both","single")) {
    arms <- strand_arms(gain,kind)
    results <- initial <- list()
    for (omit in 0:19) {
      use <- 1:19!=omit
      folds <- lapply(list(odd,!odd),function(test) list(test=use & test,
                 profile=stable_profiles(stable,use & !test,motifs)))
      current <- former <- list()
      for (i in 1:2) {
        arm <- arms[[i]]
        w <- colSums(arm$w[use,,drop=FALSE])
        y <- colSums(arm$y[use,,drop=FALSE])
        after <- score_components(w,y,motifs,uniform)
        before <- score_components(w,y,motifs,uniform,TRUE)
        checks[[length(checks)+1L]] <- data.frame(pair,kind,omit,arm=i,
            initial_orthogonality=before$orthogonality,corrected_orthogonality=after$orthogonality,
            initial_identity=before$error,corrected_identity=after$error)
        adjusted <- bias_adjusted(arm,folds,motifs)
        current[[i]] <- 100*c(after$values,adjusted)
        former[[i]] <- 100*c(before$values[1:4],adjusted)
      }
      results[[omit+1L]] <- current[[2]]-current[[1]]
      initial[[omit+1L]] <- former[[2]]-former[[1]]
    }
    fits[[paste(pair,kind)]] <- do.call(rbind,results)
    early[[paste(pair,kind)]] <- do.call(rbind,initial)
  }
}
quality <- bind_rows(checks)
write_precise(quality,file.path(strand_tables,"projection_checks.tsv"))

# 4. Refit throughout every omission, then average pairs. The
# intermediate correction preceded the final uniform sensitivity.
summarize_projection <- function(values) {
  rows <- list()
  for (measure in c("both","single")) {
    one <- values[[paste(1,measure)]]
    two <- values[[paste(2,measure)]]
    samples <- list("1"=one,"2"=two,mean=(one+two)/2)
    for (pair in names(samples)) for (metric in colnames(one)) {
      rows[[length(rows)+1L]] <- data.frame(measure,pair,metric,genomic_summary(samples[[pair]][,metric]))
    }
  }
  bind_rows(rows)
}
previous <- summarize_projection(early)
report <- summarize_projection(fits)
revised <- filter(report,!startsWith(metric,"uniform"))
changes <- inner_join(previous,revised,by=c("measure","pair","metric"),relationship="one-to-one",
         suffix=c("_initial","_revised")) %>%
   mutate(delta=estimate_revised-estimate_initial,sign_change=sign(estimate_initial)!=sign(estimate_revised),
          initial_resolved=lo_initial*hi_initial>0,revised_resolved=lo_revised*hi_revised>0)
print(filter(changes,pair=="mean") %>% select(measure,metric,estimate_initial,estimate_revised,delta))
print(table(changes$initial_resolved,changes$revised_resolved))
write_precise(previous,file.path(strand_history,"unweighted_context.tsv"))
write_precise(revised,file.path(strand_history,"weighted_context.tsv"))
write_precise(changes,file.path(strand_history,"context_changes.tsv"))
write_precise(report,file.path(strand_tables,"context.tsv"))
saveRDS(list(earlier=early,current=fits),file.path(strand_tables,"projection_slopes.rds"))
cat("Saved historical values and",nrow(report),"current estimates in",strand_tables,"\n")
