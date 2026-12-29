# 79_same_sites/section_79a_common_positions.R
# Which CpGs can carry a window comparison into both strand assays?
# Unit: a selected genomic CpG, a 500 bp window and its supporting library pairs.
# Inputs: 45l and 45ae windows, 53d scores, 55a control assignments,
# 56a panel, 57a and 58c paired strand measurements, 01f donor bridge.
# Outputs: 79_same_sites/tables/{window_dna.rds,score_differences.tsv.gz,dyads.rds,
# support.tsv} and 79_same_sites/regions/assignments.tsv
# Working directory: research/R
# Rscript 79_same_sites/section_79a_common_positions.R

suppressPackageStartupMessages(library(dplyr))
source("79_same_sites/linked_sites.R")
dir.create(same_tables,recursive=TRUE,showWarnings=FALSE)
dir.create(same_bed,recursive=TRUE,showWarnings=FALSE)
pooled <- "45_acquisition/tables/full_panel.rds"
calibration <- read.delim("55_regulatory/tables/calibration_gain_quadratic.tsv")
windows <- read_grid()
profiles <- read_preferences()
data <- paired_strands()
panel <- data$panel
pools <- data$pools
jobs <- chemical_assignments(pools)

# 1. Rebuild the compact input to the original laptop check. For
# windows use the ordered, pooled percentages from 45ae. The strand
# measurements in the second calculation will give the two sides equal weight.
keep <- c("chrom","start","n",unlist(lapply(0:15,function(i) paste0(c("total","mc","hmc"),i))))
dna <- readRDS(pooled)[keep]
stopifnot(identical(dna$chrom,windows$chrom),all(dna$start==windows$start),
          all(dna$n==windows$n),!anyDuplicated(dna[c("chrom","start")]))
print(head(select(dna,chrom,start,n,total9,total13)))
saveRDS(dna,file.path(same_tables,"window_dna.rds"))

# 2. Rebuild the reverse-complement lookup by following all six variable
# bases. The standard deviation belongs to one orientation, so the
# differences must not be standardized again.
direct <- profiles$profiles["forward", ,same_scores[1:4]]
opposite <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(profiles$words)))
j <- match(opposite,profiles$words)
stopifnot(identical(j,profiles$complement+1L),identical(j[j],1:4096),
          max(abs(sqrt(colMeans(direct^2))-1))<1e-10)
score <- direct-direct[j, ]
stopifnot(all(score== -score[j, ]))
terms <- data.frame(word=profiles$words,score,row.names=NULL)
write_precise(terms,file.path(same_tables,"score_differences.tsv.gz"))
design <- cbind(score[panel$code+1L, ],score[panel$shift+1L,c("A","TM")])
dimnames(design) <- list(NULL,same_scores)
stopifnot(max(abs(design-data$design[,-1]))<1e-12)
print(head(terms))

# 3. An adult dyad must be interpretable on exactly the same sites
# in both technologies. Requiring coverage in juvenile pools as well
# keeps the age comparison on that support. Leave other rows visible.
site <- grid_index(panel,windows)
dyads <- data.frame(panel_index=seq_len(nrow(panel))-1L,site,
     panel[c("chrom","start","pos0","tail","background")],
     evoC_depth=data$common,joint_depth=data$joint,design,row.names=NULL)
dyads$eligible <- dyads$tail & dyads$joint_depth>=1
print(with(dyads,table(tail,matched=!is.na(site),eligible)))
print(data$samples)
saveRDS(dyads,file.path(same_tables,"dyads.rds"))

# 4. Reconstruct discovery and evaluation from names. No selected pool
# or calibration pool contributes to the four test outcomes. The screen
# number refers to the discovery suffix at P12 and discovery batch in adults.
assignment <- support <- list()
arms <- marker_arms(windows)
for (key in names(jobs)) {
  job <- jobs[[key]]
  young <- pools$stage=="P12"
  selected <- (young & endsWith(pools$sample_id,paste0("-",job$early))) |
              (!young & pools$batch==job$adult)
  discovery <- which(selected & pools$condition=="control")
  held <- which(!selected & toupper(substr(pools$sex,1,1))==job$sex)
  other <- which(!selected & pools$condition=="control" & !seq_len(16L) %in% held)
  name <- paste("gain","quadratic",job$screen,job$sex,sep="_")
  fit <- calibration[calibration$name==name, ]
  stopifnot(nrow(fit)==1L,all(discovery==job$selected),all(held==job$test),
    length(unique(c(discovery,held,other)))==10L,
    fit$selection==paste(discovery-1L,collapse=","),
    all(other-1L==c(fit$calibration_early,fit$calibration_adult)),
    all(held[c(1,3)]-1L==c(fit$held_early,fit$held_adult)))
  assignment[[key]] <- data.frame(column=paste0("w",key),early_screen=job$early,
      adult_screen=job$adult,sex=job$sex,
      as.list(setNames(pools$sample_id[held],c("P12_control","P12_mutant","adult_control","adult_mutant"))))
  totals <- as.matrix(dna[paste0("total",discovery-1L)])
  gain <- rowMeans(totals[,3:4])-rowMeans(totals[,1:2])>=20
  stopifnot(all(gain==windows[[paste0("gain",job$screen)]]))
  for (label in c("gain","gain_both","gain_ac_loss")) {
    marker <- switch(label,gain=TRUE,gain_both=windows$flag_both,gain_ac_loss=windows$flag_ac_loss)
    inferred <- !is.na(site) & (gain & marker)[site+1L]
    bad <- which(inferred!=panel[[paste0(label,job$screen)]])
    if (length(bad)) stop(key," ",label," first unmatched dyad ",bad[1]-1L)
  }
  observed <- dyads$eligible & gain[site+1L]
  support[[key]] <- data.frame(column=paste0("w",key),gain=sum(gain),KR=sum(gain & arms$KR),
       Ac=sum(gain & arms$Ac),both=sum(gain & arms$both),neither=sum(gain & arms$neither),
       all_common=sum(observed),strong_common=sum(observed & abs(dyads$A)>=2))
}
print(bind_rows(support))
data.table::fwrite(bind_rows(assignment),file.path(same_bed,"assignments.tsv"),sep="\t",quote=FALSE)
write_precise(bind_rows(support),file.path(same_tables,"support.tsv"))
cat(nrow(dyads),"sampled sites and",nrow(dna),"windows saved in",same_tables,"\n")
