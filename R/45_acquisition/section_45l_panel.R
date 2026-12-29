# 45_acquisition/section_45l_panel.R
# Which positions ever enter either large developmental tail?
# Unit: one unique 500 bp tile before averaging split-specific results.
# Inputs: 45a DNA, 45f annotation, 45h signals, 45j counts and means,
# 42a–c reference state membership and CPM values.
# Outputs: 45_acquisition/tables/{panel.rds,panel_cre.rds,windows.rds,panel_check.tsv}.
# Working directory: research/R
# Rscript 45_acquisition/section_45l_panel.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/chromatin_groups.R")
source("45_acquisition/nearest_element.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
pools <- read.delim(file.path(tables,"libraries.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
autosomes <- paste0("chr",1:19)
codes <- c("11","12","21","22")
data.table::setDTthreads(1L)

# 1. Screen each assignment independently. The union of its tails is
# useful for follow-ups, but using the union to estimate a held-out effect
# would reintroduce the selection samples.
select_tail <- function(chr) {
  x <- region_table(chr,include_depth=TRUE)
  votes <- list()
  for (e in 1:2) for (a in 1:2) {
    idx <- age_roles(e,a,pools)$screen
    y <- as.matrix(x[paste0("total",idx-1L)])
    change <- rowMeans(y[,3:4]) - rowMeans(y[,1:2])
    votes[[paste0("gain",e,a)]] <- change>=20
    votes[[paste0("loss",e,a)]] <- change<= -20
  }
  keep <- Reduce("|",votes)
  selected <- x[keep, ]
  membership <- as.data.frame(votes)[keep, ]
  for (name in c("gain","loss"))
    membership[[paste0(name,"_votes")]] <- rowSums(membership[paste0(name,codes)])
  scores <- list()
  for (e in 1:2) for (a in 1:2) {
    z <- trajectory_values(selected,e,a,pools)
    scores[[paste0(e,a)]] <- setNames(z[panel_scores],paste0(panel_scores,e,a))
  }
  flags <- as.data.frame(joint_groups(selected)[panel_signals])
  names(flags) <- paste0("flag_",names(flags))
  cat(chr,nrow(selected),"distinct windows\n")
  bind_cols(selected,membership,bind_cols(scores),flags)
}
parts <- parallel::mclapply(autosomes,select_tail,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(parts,is.data.frame,TRUE))
if (length(failed)) stop(autosomes[failed[1]]," ",parts[[failed[1]]])
panel <- bind_rows(parts)
stopifnot(!anyDuplicated(panel[c("chrom","start")]),all(panel$center==panel$start+250))
print(with(panel,table(gain_votes,loss_votes)))
saveRDS(panel,file.path(tables,"panel.rds"),compress=FALSE)

# 2. Keep the distance even for the nearest candidate. A center more than
# 500 bp away does not count toward the linked-element total.
atlas <- atlas_activity()
linked <- nearest_element(panel,atlas)
saveRDS(linked,file.path(tables,"panel_cre.rds"))
print(head(data.frame(panel[c("chrom","center","gain_votes","loss_votes")],
                      linked[c("cre_peak","cre_distance","cre_ref_type")])))

# 3. The compact panel includes the flags and all four held-out estimates.
# It is the coordinate source for the local RNA counts in chapter 18.
context <- c("chrom","start","end","center","n","nref","n5","visible","gc","masked_cg","any_tss",
  "transcript_start","coding_start","refseq_start","cage","cage_cerebellum","island","island_unmasked",
  "coding_body","all_body","exon","repeats","repeats_bp","distal","ring_gain","ring_tested",
  "ub_gain","ub_tested","atac_gain","atac_loss","ac_gain","ac_loss","me3_gain")
by_split <- unlist(lapply(codes,function(code) paste0(c("gain","loss",panel_scores),code)))
by_mark <- unlist(lapply(exposures,function(mark) paste(mark,c("c","d","pool","strict","df"),sep="_")))
keep <- c(context,"gain_votes","loss_votes",by_split,paste0("flag_",panel_signals),by_mark)
elements <- c("cre_peak","cre_order","cre_distance","cre_ref_type","cre_gc_trajectory")
windows <- bind_cols(panel[keep],linked[elements])
saveRDS(windows,file.path(tables,"windows.rds"))
stopifnot(identical(windows, readRDS(file.path(tables,"windows.rds"))))

# 4. Compare direct votes and per-window means with the independent
# chromosome aggregates for the same groups, including all exclusions.
summary <- data.table::fread(file.path(tables,"reach_splits.tsv.gz"),data.table=FALSE,na.strings="NA")
checks <- list()
for (e in 1:2) for (a in 1:2) for (tail in c("gain","loss")) {
  code <- paste0(e,a)
  group <- paste0(tail,20)
  selected <- windows[[paste0(tail,code)]]
  for (label in c(panel_signals,"all")) {
    use <- if (label=="all") selected else selected & windows[[paste0("flag_",label)]]
    ref <- summary[summary$early==e & summary$late==a & summary$model=="main" &
                   summary$group==group & summary$signal==label, ]
    stopifnot(nrow(ref)==1L,sum(use)==ref$n)
    for (field in panel_scores)
      stopifnot(abs(mean(windows[[paste0(field,code)]][use])-ref[[field]]) < 1e-8)
    checks[[length(checks)+1L]] <- data.frame(group,early=e,late=a,signal=label,n=sum(use),
      coordinates=nrow(unique(windows[use,c("chrom","center")])),distal=sum(windows$distal[use]),
      independent_elements=n_distinct(windows$cre_order[use & windows$cre_distance<=500]),
      median=median(windows[[paste0("total_adult",code)]][use]),
      median_interaction=median(windows[[paste0("total_interaction",code)]][use]))
  }
}
write_precise(bind_rows(checks),file.path(tables,"panel_check.tsv"))
cat(nrow(windows),"windows and",ncol(windows),"fields saved in",tables,"\n")
