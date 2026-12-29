# 59_masking/section_59f_landmark_contrasts.R
# Does remapping affect the late versus early signal at fixed external sites?
# Unit: one library mean on a landmark set within a mapping reference.
# Inputs: 59e paired counts, 45u RING1B sets, 46 summit properties, 20e Frank ratios.
# Outputs: 59_masking/tables/landmarks_{study}_{counts,libraries,effects}.tsv.gz,
# landmark_members.rds and acetylation_check.tsv
# Working directory: research/R
# Rscript 59_masking/section_59f_landmark_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/marker_comparisons.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
sites <- readRDS(file.path(mask_tables,"landmark_sites.rds"))
ring <- readRDS("45_acquisition/tables/ring_early_only.rds")
controls <- readRDS("46_ring_dna/tables/properties.rds")
panels <- names(pairs_by_study)
comparisons <- data.frame(left=c("Late","R_gain","R_gain_distal","Ub_gain","Ub_both_Ac"),
                        right=c("Early","R_below","R_below_distal","Ub_loss","Ub_both_noAc"))

# 1. Take the original Frank, H2AK119ub and RING1B sets. Separate
# the sites gaining both marks by presence of a control H3K27ac
# peak. This criterion differs from the mutant acetylation response.
ub <- which(sites$source=="ub")
y <- controls[controls$panel=="ub", ]
matched <- match(sites$row[ub],y$row)
stopifnot(!anyNA(matched),!anyDuplicated(y$row),all(y$chrom[matched]==sites$chrom[ub]),
             all(y$center[matched]==sites$center[ub]),!anyNA(y$ctrl_ac[matched]))
acetylated <- logical(nrow(sites))
acetylated[ub] <- y$ctrl_ac[matched]
gain <- sites$source=="ub" & sites$direction=="gain"
both <- gain & sites$ring_direction=="gain"
fixed <- list(Late=which(sites$source=="frank" & sites$direction=="Late"),
       Early=which(sites$source=="frank" & sites$direction=="Early"),
       Ub_gain=which(gain),Ub_loss=which(sites$source=="ub" & sites$direction=="loss"),
       Ub_both=which(both),Ub_both_Ac=which(both & acetylated),Ub_both_noAc=which(both & !acetylated))
print(lengths(fixed))

# 2. The early-only low-DNA screen has four possible normal-pool
# assignments. Match each RING1B summit to its exact coordinate,
# never just a row from a different assay.
lookup <- data.frame(sites,position=seq_len(nrow(sites))) %>%
              filter(source=="ring") %>% select(source,row,chrom,center,position)
linked <- ring %>% rename(source=panel) %>%
     left_join(lookup,by=c("source","row","chrom","center"),relationship="many-to-one")
if (anyNA(linked$position)) {print(head(filter(linked,is.na(position))));stop("Unmatched RING1B summit")}
sets <- list()
for (part in split(linked,paste0(linked$early,linked$late))) {
  id <- paste0(part$early[1],part$late[1])
  groups <- fixed
  for (arm in c("R_gain","R_below")) {
    z <- part[part$group==arm, ]
    expected <- if (arm=="R_gain") "gain" else "other"
    stopifnot(!anyDuplicated(z$position),all(sites$direction[z$position]==expected))
    groups[[arm]] <- z$position
    groups[[paste0(arm,"_distal")]] <- z$position[z$distal]
  }
  sets[[id]] <- groups
}
print(sapply(sets,lengths))
saveRDS(sets,file.path(mask_tables,"landmark_members.rds"))

# 3. Inspect one library before combining conditions. In the
# normal mice P94 and P12 identify age and collection together.
one <- selected_pairs("ac_2","lab")[1, ]
example <- landmark_counts(one,sets)
print(filter(example,screen==11,group %in% c("Late","Early"),method=="unique"))
for (study in panels) {
  samples <- bind_rows(lapply(paired_indices(study),function(index) selected_pairs(study,index)))
  observed <- bind_rows(lapply(seq_len(nrow(samples)),function(i) landmark_counts(samples[i, ],sets)))
  if (study=="ac_2") {
    # Match the two regions and all six fragment definitions to
    # chapter 20 before interpreting the change under the full index.
    known <- data.table::fread("20_fragments/tables/H3K27acLate_ratios.tsv.gz",data.table=FALSE) %>%
       filter(numerator=="FrankLate",denominator=="FrankEarly",metric=="core_ratio") %>%
       select(sample,method,a,b,c,d)
    shared <- observed %>% filter(screen==11L,reference=="lab",group %in% c("Late","Early")) %>%
         left_join(known,by=c("label"="sample","method"),relationship="many-to-one") %>%
         mutate(center_error=center/n-if_else(group=="Late",a,b),flank_error=flank/n-if_else(group=="Late",c,d))
    print(summarise(shared,means=2*n(),max_error=max(abs(c(center_error,flank_error)))))
    stopifnot(max(abs(c(shared$center_error,shared$flank_error)))<1e-10)
    write_precise(shared,file.path(mask_tables,"acetylation_check.tsv"))
  }
  # 4. Average across the four DNA screens before averaging across
  # libraries. The latter are the actual biological observations.
  libraries <- observed %>% group_by(run,label,collection,reference,condition,group,method) %>%
      summarise(signal=mean(signal),local=mean(local),n=n(),.groups="drop")
  stopifnot(all(libraries$n==4L))
  contrasts <- bind_rows(lapply(seq_len(nrow(comparisons)),function(i)
             paired_landmarks(libraries,comparisons$left[i],comparisons$right[i])))
  estimates <- bind_rows(libraries,contrasts)
  if (study!="normal") stopifnot(all((estimates %>% group_by(reference,group,method,collection) %>%
                            summarise(both=n_distinct(condition),.groups="drop"))$both==2L))
  effects <- estimates %>% mutate(after=condition %in% c("P94","mutant")) %>%
        group_by(reference,group,method) %>% summarise(n=sum(after),
                signal=mean(signal[after])-mean(signal[!after]),
                local=mean(local[after])-mean(local[!after]),.groups="drop")
  print(filter(effects,method=="unique",grepl("_vs_",group)))
  file <- file.path(mask_tables,paste0("landmarks_",study))
  write_precise(observed,paste0(file,"_counts.tsv.gz"))
  write_precise(estimates,paste0(file,"_libraries.tsv.gz"))
  write_precise(effects,paste0(file,"_effects.tsv.gz"))
  cat(study,nrow(effects),"landmark effects in",mask_tables,"\n")
}
