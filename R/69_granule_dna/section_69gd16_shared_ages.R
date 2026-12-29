# 69_granule_dna/section_69gd16_shared_ages.R
# At shared CpGs, is the chemical composition of the age change similar?
# Unit    One common dyad, both strands, all 16 evoC and four Laas libraries.
# Inputs  69gd15 joined age series, reference scores and group definitions.
# Outputs 69_granule_dna/tables/shared_ages*.tsv and shared_deletions.rds.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd16_shared_ages.R

source("69_granule_dna/age_series.R")
source("69_granule_dna/endpoint_counts.R")
source("shared/precision.R")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
data <- readRDS(file.path(out,"shared_input.rds"))
cutoffs <- 1:3
arms <- c("gain","loss")
design <- data$design
a <- design[,"A"]
tests <- list(slope=rep(TRUE,nrow(design)),strong=abs(a)>=2,
              aligned=abs(a)>=1 & sign(a)*design[,"TM"]>=0.5)

# 1. Screen 11 used P12 suffix 1 and adult batch 1. Average the other
# two pools equally, leaving the original screening pools out. The
# Laas comparison has only a single preparation at each nominal age.
roles <- held_out_pools(data$libraries,"11")
print(data$libraries[unlist(roles),])
main <- which(data$depth>=1L & data$panel$gain11)
print(data$panel[main[1],1:7])
example <- shared_outcomes(data,"11",main[1:3])
print(example[1,,])
cat(length(main),"common gain dyads including",sum(!data$panel$tail[main]),
    "selected only by the background draw\n")

# 2. Require 200 sites after every deletion for a slope, 100 for a gap.
# Keep the individual site indices and failed depth choices alongside
# successful estimates. The age difference is Laas minus lab change.
plans <- expand.grid(rule=names(tests),minimum=cutoffs,group=arms,screen=assignment_ids,
                     stringsAsFactors=FALSE)
coverage <- included <- fits <- list()
for (i in seq_len(nrow(plans))) {
  p <- plans[i,]
  target <- data$panel[[paste0(p$group,p$screen)]]
  ids <- which(target & data$depth>=p$minimum & tests[[p$rule]])
  included[[i]] <- ids
  chr <- data$chromosome[ids]
  smallest <- length(ids)-max(tabulate(chr,nbins=19L))
  eligible <- smallest>=if (p$rule=="slope") 200L else 100L
  coverage[[i]] <- data.frame(p[c("screen","group","minimum","rule")],n=length(ids),eligible,
           smallest,background_only=sum(!data$panel$tail[ids]),ordered_sha=rows_sha(ids))
  if (!eligible) next
  obs <- shared_outcomes(data,p$screen,ids)
  fits[[i]] <- fit_shared_ages(design[ids,],obs,chr,p$rule)
  if (p$group=="gain" && p$minimum==1L && p$rule=="slope") {
    cat("Screen",p$screen,"DNMT3A slope changes in points per SD\n")
    print(fits[[i]][1,c("Laas_age","evoC_age","age_difference"),])
  }
}
support <- do.call(rbind,coverage)
print(support[!support$eligible,1:7])
write_precise(support,file.path(out,"shared_ages_coverage.tsv"))
saveRDS(list(indices=included,estimates=fits),file.path(out,"shared_deletions.rds"))

# 3. A chemical contribution is a slope or gap measured on exactly the
# same positions. Keep the untyped fraction in lab T. Comparing different
# assay systems cannot establish a biological switch between the ages.
conditions <- unique(plans[c("group","minimum","rule")])
estimates <- list()
for (j in seq_len(nrow(conditions))) {
  p <- conditions[j,]
  rows <- which(plans$group==p$group & plans$minimum==p$minimum & plans$rule==p$rule)
  if (!all(support$eligible[rows])) next
  by_screen <- setNames(fits[rows],plans$screen[rows])
  value <- shared_interval(by_screen)
  estimates[[j]] <- data.frame(group=p$group,minimum=p$minimum,rule=p$rule,
                   value[c("effect","field")],n_min=min(support$n[rows]),n_max=max(support$n[rows]),
                   value[setdiff(names(value),c("effect","field"))])
}
comparison <- do.call(rbind,estimates)
print(subset(comparison,group=="gain" & effect=="age_difference" & field=="M_minus_H"))
write_precise(comparison,file.path(out,"shared_ages.tsv"))
cat("Saved",nrow(comparison),"matched comparisons in",out,"\n")
