# 85_window_prediction/section_85e_score_predictions.R
# How much does the control model explain outside the marker groups?
# Unit: a held window within a screen, tested sex and scoring population.
# Inputs: 85c feature names and 85d held-out predictions.
# Outputs: 85_window_prediction/tables/{context_folds,context_performance,
#          tails_tied,by_batch}.tsv and tail_sites.rds
# Working directory: research/R
# Rscript 85_window_prediction/section_85e_score_predictions.R

suppressPackageStartupMessages(library(dplyr))
source("85_window_prediction/score_windows.R")
folder <- Sys.getenv("BAP1_WINDOW_FITS",window_fits)
np <- reticulate::import("numpy",convert=FALSE)
models <- prediction_names()
data.table::setDTthreads(1L)

# 1. Inspect the female outcome from adult batch 2 among sites with
# a measured H2AK119ub increase. Q² compares prediction error to the
# variation about the observed mean in this evaluation set.
first <- held_cohort(1L,"F","core",folder) %>% filter(Ub_hi)
example <- prediction_score(first,"control",np)
print(example$estimate[1:10])
print(first[match(head(example$low),first$site),c("site","chrom","start","arm","control","response")])
print(mean((first$response-first$control)^2))
print(mean((first$response-mean(first$response))^2))

# 2. A cutoff on the measured U response changes which sites are
# scored. It never determines the control-only fit. Keep unmarked
# windows separately to check resolution outside the marker selection.
parts <- tail_sites <- ties <- list()
for (screen in 1:2) for (sex in c("F","M")) for (outcome in c("core","shape")) {
  frame <- held_cohort(screen,sex,outcome,folder)
  populations <- list(all=rep(TRUE,nrow(frame)),U=frame$Ub_hi,
                      U_neither=frame$Ub_hi & frame$arm=="other",neither=frame$arm=="other")
  for (name in names(populations)) {
    d <- frame[populations[[name]], ]
    for (model in models) {
      x <- prediction_score(d,model,np)
      id <- paste(screen,sex,outcome,name,model)
      parts[[id]] <- data.frame(population=name,x$estimate,screen,test_sex=sex,outcome)
      tail_sites[[id]] <- x[c("low","high")]
      ties[[id]] <- data.frame(screen,test_sex=sex,outcome,population=name,model,
                                low_tie=x$ties[1],high_tie=x$ties[2],row.names=NULL)
    }
  }
  cat("Scored",screen,sex,outcome,nrow(frame),"held sites\n")
}
scores <- bind_rows(parts)
tied <- bind_rows(ties)
print(table(tied$low_tie,tied$high_tie))
saveRDS(tail_sites,file.path(window_tables,"tail_sites.rds"))
write_precise(tied,file.path(window_tables,"tails_tied.tsv"))
write_precise(scores,file.path(window_tables,"context_folds.tsv"))

# 3. Average the chromosome deletions over all four screen-by-sex
# combinations before measuring dispersion. The recorded half-width
# uses a rounded t critical value and the population SD of the 19 scores.
totals <- scores %>% group_by(population,model,outcome) %>%
  summarise(across(c(n,q2,rho,all_of(autosomes)),mean),
            across(c(low,high,cross_signal),group_mean32),.groups="drop")
jackknife <- as.matrix(totals[autosomes])
totals$interval <- 2.100922*sqrt(18)*sqrt(rowMeans((jackknife-rowMeans(jackknife))^2))
results <- select(totals,-all_of(autosomes))
print(filter(results,population=="U",outcome=="core") %>% select(model,q2,rho,low,high,interval))
write_precise(results,file.path(window_tables,"context_performance.tsv"))

# 4. Keep the two adult evaluation batches separate. The H3K36me2
# donors overlap the second batch only. The score is not a percent
# of sites correctly classified and can be negative.
by_batch <- scores %>% mutate(adult_batch=3L-screen) %>%
  group_by(adult_batch,population,outcome,model) %>%
  summarise(n=dplyr::first(n),q2=mean(q2),rho=mean(rho),.groups="drop")
print(filter(by_batch,population=="U",outcome=="core") %>%
      select(adult_batch,model,q2) %>% tidyr::pivot_wider(names_from=adult_batch,values_from=q2))
write_precise(by_batch,file.path(window_tables,"by_batch.tsv"))
cat(nrow(scores),"held score rows and",nrow(results),"averages in",window_tables,"\n")
