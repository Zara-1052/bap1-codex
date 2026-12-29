# 79_same_sites/section_79g_transferred_effects.R
# Do opposing changes in mean modification coexist with a weaker strand slope?
# Unit: one sampled common CpG in a window under one assigned adult pool pair.
# Inputs: 79a common positions, 45l markers, 55b2 weights, 57a and 58c strand counts.
# Outputs: 79_same_sites/tables/{transfer,assignments}.tsv, transferred.rds, omissions.rds
# Working directory: research/R
# Rscript 79_same_sites/section_79g_transferred_effects.R

suppressPackageStartupMessages(library(dplyr))
source("79_same_sites/transfer_weights.R")
grid <- read_grid()
weights <- control_weights()
dyads <- same_panel()
data <- paired_strands()
jobs <- chemical_assignments()
modes <- c("raw","core","common")
groups <- c("KR","Ac")
panels <- c("all","strong")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Start with female controls in the 11 screen and the joint K4 and
# RING1B group. Windows without any fully measured sampled CpG cannot
# carry weight into the comparison. Show one such site and a retained one.
first <- jobs[["11F"]]
mass <- arm_weights(grid,weights,first,"core","KR")
selected <- distribute_mass(dyads,mass)
i <- selected$index
lost <- which(mass>0 & selected$count==0)
print(selected$support)
print(head(data.frame(site=lost-1L,grid[lost,c("chrom","start")],weight=mass[lost])))
example <- which(selected$count>=2L)[1]-1L
choose <- which(dyads$site[i]==example)
print(data.frame(dyads[i[choose],c("chrom","pos0","site","A")],
                 original=mass[example+1L],shared=selected$weight[choose]))

# 2. A strand mean is the average of its two percentages. Its change
# and the change in the regression response use the same four vectors
# of per-strand percentages here, regardless of sequencing depth.
calls <- adult_measurements(data,i,first)
print(head(cbind(calls$T_ctrl,calls$T_d,calls$EM_d)))
estimate <- fit_transfer(calls,data$design[i, ],data$chrom[i],selected$weight)
print(estimate[1:3,c("T_d_mean","EM_d_mean","T_d_slope","EM_d_slope")])

# 3. Compare equal CpG weights, a calibration-only window match and
# an extended match on additional responses. The strong subset instead
# compares the higher scoring strand with its partner in observed units.
compare_assignment <- function(job) {
  profiles <- support <- members <- list()
  for (mode in modes) for (arm in groups) {
    mass <- arm_weights(grid,weights,job,mode,arm)
    for (label in panels) {
      take <- distribute_mass(dyads,mass,raw=mode=="raw",strong=label=="strong")
      i <- take$index
      stopifnot(all(data$panel[[paste0("gain",job$screen)]][i]))
      calls <- adult_measurements(data,i,job)
      b <- fit_transfer(calls,data$design[i, ],data$chrom[i],take$weight,label=="strong")
      key <- paste(mode,arm,label)
      meta <- data.frame(mode,arm,label,screen=as.integer(job$screen),pair=paste0(job$sex,3L-job$adult))
      profiles[[key]] <- b
      members[[key]] <- data.frame(meta,panel_index=i-1L,site=dyads$site[i],weight=take$weight)
      support[[key]] <- data.frame(meta,take$support,as.list(b[1, ]))
    }
  }
  for (mode in modes) for (label in panels)
     profiles[[paste(mode,"KR_minus_Ac",label)]] <-
       profiles[[paste(mode,"KR",label)]]-profiles[[paste(mode,"Ac",label)]]
  cat(job$screen,job$sex,length(members),"transferred populations\n")
  list(members=bind_rows(members),support=bind_rows(support),profiles=profiles)
}
results <- parallel::mclapply(jobs,compare_assignment,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(results[[bad[1L]]])
names(results) <- names(jobs)

# 4. Average the within-assignment differences and recompute the same
# estimates over 19 genomic omissions. Report the four named adult pairs
# separately. A P12 control column describes the adult comparison's
# screen and does not name a specific P12 library.
profiles <- lapply(results,"[[","profiles")
assignments <- bind_rows(lapply(results,"[[","support"))
members <- bind_rows(lapply(results,"[[","members"))
summaries <- list()
for (mode in modes) for (arm in c(groups,"KR_minus_Ac")) for (label in panels)
  summaries[[paste(mode,arm,label)]] <- summarize_transfer(profiles,mode,arm,label,jobs)
estimates <- bind_rows(summaries)
print(assignments %>% group_by(mode,arm,label) %>%
     summarise(min_sites=min(sites),max_sites=max(sites),min_mass=min(mass),max_mass=max(mass),.groups="drop"))
print(estimates %>% filter(mode=="core",label=="all",
      item %in% c("T_d_mean","EM_d_mean","T_d_slope","EM_d_slope")))
write_precise(assignments,file.path(same_tables,"assignments.tsv"))
write_precise(estimates,file.path(same_tables,"transfer.tsv"))
saveRDS(members,file.path(same_tables,"transferred.rds"))
saveRDS(profiles,file.path(same_tables,"omissions.rds"))
cat(nrow(estimates),"estimates and",nrow(members),"site memberships in",same_tables,"\n")
