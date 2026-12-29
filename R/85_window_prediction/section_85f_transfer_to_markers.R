# 85_window_prediction/section_85f_transfer_to_markers.R
# Can a model trained outside both marker groups recover their mean changes?
# Unit: held window in a screened group or a matched arm of the same screen.
# Inputs: 81d raw-U weights, 85b eligible windows and 85d held predictions.
# Outputs: 85_window_prediction/tables/{context_transfer,context_groups,
#          marker_averages}.tsv and transfer_members.tsv.gz
# Working directory: research/R
# Rscript 85_window_prediction/section_85f_transfer_to_markers.R

suppressPackageStartupMessages(library(dplyr))
source("85_window_prediction/score_windows.R")
folder <- Sys.getenv("BAP1_WINDOW_FITS",window_fits)
map <- study_inputs()[c("row","site","chrom","start")]
weights <- assigned_weights() %>% filter(comparison=="raw_U")
fields <- c("response","other_sex",prediction_names())
np <- reticulate::import("numpy",convert=FALSE)
data.table::setDTthreads(1L)

# 1. Select only the two screens with matching early suffix and adult
# batch. The narrower screen here checks three bands, without the full
# spatial profile restriction in 84. Allow lost weight and report it.
first <- filter(weights,assignment=="w11F",group=="KR")
eval <- held_cohort(1L,"F","core",folder)
available <- inner_join(first,map,by="row",relationship="one-to-one")
excluded <- anti_join(first,available,by="row")
print(head(excluded))
example <- inner_join(available,eval,by=c("site","chrom","start"),relationship="one-to-one")
print(head(select(example,site,row,chrom,start,weight,response,control,all,all_other)))
print(c(before=sum(first$weight),after=sum(example$weight)))
print(weighted.mean(example$response,example$weight))

# 2. Repeat for the other screen, sex and response. A model ending in
# _other was fitted outside both marker groups and their intersection.
matched <- membership <- unweighted <- list()
for (screen in 1:2) for (sex in c("F","M")) for (outcome in c("core","shape")) {
  frame <- held_cohort(screen,sex,outcome,folder)
  assignment <- paste0("w",screen,screen,sex)
  w <- weights[weights$assignment==assignment, ]
  candidate <- left_join(w,map,by="row",relationship="one-to-one")
  scored <- left_join(candidate,frame,by=c("site","chrom","start"),relationship="one-to-one")
  membership[[assignment]] <- scored[c("assignment","row","site","group","weight","Ub_hi")]
  paired <- scored[!is.na(scored$arm), ]
  stopifnot(all(paired$arm==paired$group),all(paired$Ub_hi))
  for (arm in c("Ac","KR")) {
    z <- paired[paired$group==arm, ]
    stopifnot(sum(z$weight)>.90)
    mu <- vapply(z[fields],weighted.mean,0,w=z$weight)
    matched[[length(matched)+1L]] <- data.frame(screen,test_sex=sex,outcome,arm,
                                                n=nrow(z),mass=sum(z$weight),as.list(mu))
  }

  # 3. Retain the larger populations before weighting. The U filter
  # and marker classes are two different axes of selection.
  for (high in c(TRUE,FALSE)) {
    cohort <- if (high) frame[frame$Ub_hi, ] else frame
    for (arm in sort(unique(cohort$arm),method="radix")) {
      a <- cohort[cohort$arm==arm, ]
      means <- vapply(a[fields],mean,0)
      for (k in c("response","other_sex")) means[k] <- mean32(a[[k]],np)
      unweighted[[length(unweighted)+1L]] <- data.frame(screen,test_sex=sex,outcome,ub_filter=high,
                                                     arm,n=nrow(a),as.list(means))
    }
  }
}
transfer <- bind_rows(matched)
groups <- bind_rows(unweighted)
members <- bind_rows(membership) %>% mutate(kept=!is.na(Ub_hi))
average <- transfer %>% group_by(outcome,arm) %>% summarise(across(where(is.numeric),mean),.groups="drop")
print(average %>% select(outcome,arm,response,cpg_k36,control,early_U,plus_KR,control_other,all_other))
print(groups %>% filter(ub_filter,outcome=="shape") %>% group_by(arm) %>%
        summarise(across(c(response,cpg_k36,control,control_other,all),mean)))
write_precise(transfer,file.path(window_tables,"context_transfer.tsv"))
write_precise(groups,file.path(window_tables,"context_groups.tsv"))
write_precise(members,file.path(window_tables,"transfer_members.tsv.gz"))
write_precise(average,file.path(window_tables,"marker_averages.tsv"))
cat(nrow(transfer),"matched and",nrow(groups),"unweighted comparisons saved in",window_tables,"\n")
