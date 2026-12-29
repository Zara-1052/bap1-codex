# 56_pilot/section_56pi08_which_side_changes.R
# Does a change in discordant calls reflect their frequency or their orientation?
# Unit: one mouse or a within-batch contrast under one of four screens.
# Inputs: 56pi07 allocation_cells.rds, including exact motif by chromosome.
# Outputs: 56_pilot/tables/pilot_allocation*.tsv.gz and pilot_allocation_issues.tsv,
# allocation_omissions.tsv.gz and missing_motifs.tsv.
# Working directory: research/R
# Rscript 56_pilot/section_56pi08_which_side_changes.R

suppressPackageStartupMessages(library(dplyr))
source("56_pilot/allocation_changes.R")
cells <- readRDS(file.path(pilot_folder,"allocation_cells.rds"))
support <- cells$support
controls <- which(support$sample %in% pilot_ids[1:2])
partner <- function(i) {
  b <- pilot_batch[match(support$sample[i],pilot_ids)]
  same <- support$coverage==support$coverage[i] & support$group==support$group[i] &
          support$screen==support$screen[i] & support$class_name==support$class_name[i]
  j <- which(same & support$sample==pilot_ids[pilot_pairs[[b]][2]])
  stopifnot(length(j)==1L)
  j
}

# 1. Follow the aligned sequence group for 3139 and 3391. Both
# animals contribute their own supported sites. The motif comparison
# then restricts the two sets of observations to shared 8-mers.
i <- with(support,which(sample=="ctrl_3139" & group=="gain" & screen=="12" &
                      coverage=="all" & class_name=="both"))
a <- cells$results[[i]]
b <- cells$results[[partner(i)]]
print(rbind(control=a$estimates[1,],mutant=b$estimates[1,]))
print(change_in_gap(a$estimates,b$estimates)[1,])
print(matched_allocation(a,b)[1,])

# 2. Keep each animal and each successful paired comparison, including
# the signed slopes from all measured sequences. Index the fitted
# quantities by their term names before combining the different units.
record <- function(tags,x) {
  stopifnot(nrow(x)==20L,all(is.finite(x)))
  if (tags$class_name=="adjusted") tags$class_name <- "log2_odds"
  data.frame(tags[rep(1,ncol(x)),],term=colnames(x),t(x),row.names=NULL)
}
eligible <- support$issue==""
issues <- support[!eligible,allocation_key]
issues$error <- support$issue[!eligible]
values <- lapply(which(eligible),function(j) {
  record(support[j,c(allocation_key,"n_sites","n_discordant")],cells$results[[j]]$estimates)
})
missing <- list()
for (i in controls) {
  j <- partner(i)
  if (!eligible[i] || !eligible[j]) next
  a <- cells$results[[i]]
  b <- cells$results[[j]]
  tags <- support[i,allocation_key]
  tags$sample <- "mutant_minus_control"
  if (tags$class_name=="adjusted") {
    delta <- b$estimates-a$estimates
  } else {
    delta <- change_in_gap(a$estimates,b$estimates)
    exact <- matched_allocation(a,b)
    bad <- which(!is.finite(exact[,1]))
    if (length(bad)) {
      issues <- bind_rows(issues,data.frame(tags,error="no informative exact 8-mer comparison on at least one omission"))
      missing[[length(missing)+1L]] <- data.frame(tags[rep(1,length(bad)),],omitted=rownames(exact)[bad])
    } else delta <- cbind(delta,exact)
  }
  values[[length(values)+1L]] <- record(tags,delta)
}
all_fits <- bind_rows(values)
stopifnot(!anyDuplicated(all_fits[c(allocation_key,"term")]))
split_values <- all_fits %>% select(all_of(allocation_key),term,observed=full,n_sites,n_discordant)
write_precise(split_values,file.path(pilot_folder,"pilot_allocation_by_split.tsv.gz"))
write_precise(issues,file.path(pilot_folder,"pilot_allocation_issues.tsv"))
write_precise(bind_rows(missing),file.path(pilot_folder,"missing_motifs.tsv"))
write_precise(all_fits,file.path(pilot_folder,"allocation_omissions.tsv.gz"))
print(table(issues$group,issues$coverage))

# 3. Keep an individual or pair estimate if both P12 screens are
# defined. The average additionally needs both pairs. An empty
# comparison never contributes zero to the reported estimate.
by <- c("sample","coverage","group","class_name","term")
groups <- split(all_fits,do.call(paste,all_fits[by]))
results <- bind_rows(lapply(groups,allocation_summary))
print(results %>% filter(group=="gain",sample=="mutant_minus_control",summary=="average",
               term %in% c("A","D1","frequency_component","orientation_component")) %>%
               select(coverage,class_name,term,value,lo,hi))
write_precise(results,file.path(pilot_folder,"pilot_allocation.tsv.gz"))
cat(nrow(results),"summaries and",nrow(issues),"unsupported contrasts in",pilot_folder,"\n")
