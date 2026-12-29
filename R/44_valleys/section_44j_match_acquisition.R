# 44_valleys/section_44j_match_acquisition.R
# Is normal acquisition sufficient to explain the larger deficit at writer gains?
# Unit: tested RING1B summit within a held-out control assignment.
# Inputs: 44e/g/h common grid and labels, 46k/p site measurements and developmental signals.
# Outputs: 44_valleys/tables/conditional_* diagnostics, refits, observations and weights.
# Working directory: research/R
# Rscript 44_valleys/section_44j_match_acquisition.R

suppressPackageStartupMessages(library(dplyr))
source("44_valleys/segment_fate.R")
source("44_valleys/conditional_terms.R")
source("shared/decimal_input.R")
source("shared/precision.R")
tables <- "44_valleys/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
sites <- fate_sites()
assignments <- readRDS(file.path(tables,"fate_assignments.rds"))
public <- readRDS(file.path(tables,"P39Gu_joint.rds"))
labels <- data.table::fread(file.path(tables,"li_labels.tsv.gz"),data.table=FALSE)
normal <- tsv_decimal("46_ring_dna/tables/normal_features.tsv.gz",c("center","P10","P20"))
stopifnot(all(normal$center==sites$center),all(labels$center==sites$center),
          all(public$centers==sites$center),all(public$rows==sites$row))
sites[c("P10","P20")] <- normal[c("P10","P20")]

# 1. Reconstruct the cortical reference responses on common CpGs. The
# first sixteen columns are the lab pools. The two P39 Li control and
# two conditional-deletion samples precede each of the four Gu pairs.
print(public$samples)
core <- public$observations[,"core", ]
stopifnot(identical(colnames(core)[17:28],paste0("GSM",c(6346236:6346239,5683981:5683988))))
extras <- data.frame(Li_wt=rowMeans(core[,17:18]),Gu_wt=rowMeans(core[,21:22]),
          joint_N=public$n[,"core"],P39_cKO_hypo_401=labels$P39_cKO_hypo_401)
extras$Li_delta <- rowMeans(core[,19:20])-extras$Li_wt
extras$Gu_a1 <- rowMeans(core[,23:24])-extras$Gu_wt
extras$Gu_a2 <- rowMeans(core[,25:26])-extras$Gu_wt
extras$Gu_dN <- rowMeans(core[,27:28])-extras$Gu_wt
sites <- bind_cols(sites,extras)
eligible <- sites$panel=="ring" & sites$ring_direction %in% c("gain","other")
print(table(direction=sites$ring_direction[eligible],joint=sites$joint_N[eligible]>0))

# 2. A base can cease to be in a low region when a nearby fragment
# remains low. Pool both categories here. Sites outside at both ages,
# inside at both and all others offer distinct comparison populations.
match_split <- function(early,late,cutoff) {
  status <- assignments[assignments$early==early & assignments$late==late & assignments$cut==cutoff, ]
  stopifnot(all(status$center==sites$center),all(status$row==sites$row))
  first <- status$state %in% c("no_remnant","retained_part")
  sets <- list(early_only=first,outside=status$state=="outside",both=status$state=="both",
               other_than_early_only=!first)
  measured <- bind_cols(fate_measures(sites,early,late),extras)
  outputs <- list()
  for (tag in names(sets)) {
    i <- which(eligible & sets[[tag]])
    outputs[[tag]] <- conditional_contrast(sites[i, ],measured[i, ],i,tag,cutoff,early,late)
  }
  cat("Discovery halves",early,late,"cutoff",cutoff,"early-only",sum(first & eligible),"\n")
  outputs
}
jobs <- expand.grid(early=1:2,late=1:2,cut=c(30,50))
results <- parallel::mclapply(seq_len(nrow(jobs)),function(i)
                    match_split(jobs$early[i],jobs$late[i],jobs$cut[i]),mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(jobs[bad, ]);stop(results[[bad[1]]])}

# 3. Keep the complete zero-based summit indices for downstream
# library-level comparisons. Check the first exchange at the 30% cut.
parts <- unlist(results,recursive=FALSE)
collect <- function(name) bind_rows(lapply(parts,"[[",name))
weights <- collect("weights")
saveRDS(weights,file.path(tables,"conditional_weights.rds"))
print(collect("support") %>% filter(early==1,late==1,cut==30,subset=="early_only") %>%
      select(model,n1,n0,ess1,ess0,status))
for (field in c("observations","support","balance","omissions"))
  write_precise(collect(field),file.path(tables,paste0("conditional_",field,".tsv.gz")))
cat(nrow(weights),"summit weights and diagnostics saved in",tables,"\n")
