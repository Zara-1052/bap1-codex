# 56_direction/section_56n_chemical_differences.R
# Does the age change in a strand gap persist in both chemical measurements?
# Unit: an age contrast among four He mice, with a two-mouse nanopore comparison on common support.
# Inputs: 56m chromosome totals, orientation and within-site chemical definitions.
# Outputs: 56_direction/tables/channels.tsv.gz, channel_age_exchanges.tsv and channel_estimates.rds.
# Working directory: research/R
# Rscript 56_direction/section_56n_chemical_differences.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/chemical_channels.R")
table <- data.table::fread(file.path(direction_tables,"channel_sums.tsv.gz"),na.strings="NA",data.table=FALSE)
combinations <- combn(1:4,2,simplify=FALSE)
labels <- expand.grid(position=channel_sides,form=channel_fields,stringsAsFactors=FALSE)
fields <- paste(labels$form,labels$position,sep="_")

# 1. Compare within each screen. The He pair mean gives equal
# weight to mice even when the two libraries have very different depths.
# Use all four age assignments on the same given set of positions.
cohort_profiles <- function(group) {
  ids <- if (startsWith(group$support[1],"common")) channel_mice else channel_mice[1:4]
  col <- unlist(lapply(ids,function(name) paste(name,fields,sep="_")))
  total <- screen_totals(group,c("n",col))
  n <- vapply(total,function(m) m[,"n"],numeric(20L))
  if (min(n)<40) {print(group[1,channel_keys]);stop("Insufficient common measurements")}
  selected <- lapply(total,function(values) {
    mice <- setNames(lapply(ids,function(mouse) {
      d <- values[,paste(mouse,fields,sep="_")]/values[,1]
      colnames(d) <- fields
      stopifnot(max(abs(d[,"T_gap"]-d[,"H_gap"]-d[,"T_minus_H_gap"]))<1e-8)
      d
    }),ids)
    mice$W7 <- (mice$W7_1+mice$W7_2)/2
    mice$W79 <- (mice$W79_1+mice$W79_2)/2
    mice$W_age <- mice$W79-mice$W7
    if (length(ids)==6L) {
      mice$N8 <- (mice$N8_1+mice$N8_2)/2
      mice$W7_minus_N8 <- mice$W7-mice$N8
      mice$W79_minus_N8 <- mice$W79-mice$N8
    }
    mice
  })
  list(n=n,measurements=selected)
}
first <- filter(table,support=="common_nano",class_name=="both",group=="gain")
example <- cohort_profiles(first)
display <- c("T_gap","H_gap","T_minus_H_gap","H_above_T_level","T_zero_level")
print(do.call(rbind,lapply(example$measurements[["11"]],function(z) z[1,display])))

# 2. Estimate uncertainty conditional on the measured mice and positions.
# The untyped differences can be negative. W7 minus N8 also contrasts
# tissue preparations and assays and cannot isolate a one-week age effect.
series <- split(table,do.call(paste,table[channel_keys]))
profiles <- lapply(series,cohort_profiles)
out <- exchanges <- list()
for (key in names(series)) {
  group <- series[[key]]
  n <- profiles[[key]]$n
  record <- data.frame(group[1,channel_keys],n_min=min(n[1,]),n_max=max(n[1,]),row.names=NULL)
  estimates <- profiles[[key]]$measurements
  for (sample in names(estimates[[1]])) {
    result <- screen_interval(lapply(estimates,"[[",sample))
    stopifnot(identical(as.character(result$measure),fields))
    out[[length(out)+1L]] <- data.frame(record[rep(1,nrow(result)),],sample,labels,
                                      result[,-1],row.names=NULL)
  }

  # 3. Enumerate all six choices of two older mice. Reassign only age,
  # keeping the corresponding WGBS and TAB assays together within mouse.
  if (record$support!="primary") next
  for (old in combinations) {
    young <- setdiff(1:4,old)
    contrasts <- lapply(estimates,function(z) {
      mean_old <- (z[[old[1]]]+z[[old[2]]])/2
      mean_young <- (z[[young[1]]]+z[[young[2]]])/2
      mean_old[1,]-mean_young[1,]
    })
    delta <- Reduce("+",contrasts)/4
    forms <- channel_fields[1:3]
    exchanges[[length(exchanges)+1L]] <- data.frame(record[rep(1,3),],form=forms,
       as_older=paste(channel_mice[old],collapse=","),actual=all(old==3:4),
       difference=delta[paste0(forms,"_gap")],change=delta[paste0(forms,"_level")],row.names=NULL)
  }
}
# Keep the original inclusive tie tolerance for comparing an assignment
# to the maximum absolute difference. Exchanging the two ages reverses sign.
tied_max <- function(x) {
  limit <- max(abs(x))
  abs(abs(x)-limit)<=1e-7+1e-5*limit
}
test <- bind_rows(exchanges) %>% group_by(across(all_of(c(channel_keys,"form")))) %>%
       mutate(max_difference=tied_max(difference),max_change=tied_max(change)) %>% ungroup()
results <- bind_rows(out)
print(results %>% filter(class_name=="both",support=="common_nano",group=="gain",position=="gap",
           form %in% channel_fields[1:3],sample %in% c("W7","W79","W_age","N8")) %>%
           select(sample,form,value,lo,hi))
print(filter(test,actual,group=="gain",class_name=="both"))
write_precise(results,file.path(direction_tables,"channels.tsv.gz"))
write_precise(test,file.path(direction_tables,"channel_age_exchanges.tsv"))
saveRDS(profiles,file.path(direction_tables,"channel_estimates.rds"))
cat(nrow(results),"estimates and",nrow(test),"age assignments saved in",direction_tables,"\n")
