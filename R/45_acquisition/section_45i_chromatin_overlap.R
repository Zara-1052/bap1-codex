# 45_acquisition/section_45i_chromatin_overlap.R
# At which normal trajectories do higher H3K4me3 and RING1B coincide?
# Unit: an eligible autosomal tile, stratified by control DNA and chromatin.
# Inputs: 45a DNA tiles, 45f annotations, 45h fragment signals.
# Outputs: 45_acquisition/tables/reach_totals.rds and reach_chrom.tsv.gz
# Working directory: research/R
# Rscript 45_acquisition/section_45i_chromatin_overlap.R

source("45_acquisition/chromatin_groups.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
pools <- read.delim(file.path(tables,"libraries.tsv"))
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Count the intersection on one chromosome. A tile lacking a positive
# call can have insufficient reads or a change below threshold. Inspect both.
example <- region_table("chr19")
score <- trajectory_values(example,1,1,pools)
screen <- score$screen >= 20
gains <- joint_groups(example)
print(table(H3K4me3=gains$k4[screen],RING1B=gains$ring[screen]))
first <- which(screen & gains$both)[1]
print(example[first,c("start","k4_pool","k4_d","ring_pool","ring_d","distal")])
print(score[first,c("screen","total_normal","total_adult","total_interaction")])

# 2. Separate the DNA effect, initial level, chromatin response and
# difference between near and flank response. The latter was a float32.
region_measures <- function(x,scores) {
  keep <- c("screen","total_P12_ctrl","total_adult_ctrl","total_normal","total_mut_age","total_P12",
            "total_adult","total_interaction","mc_adult","hmc_adult","adult_down5","adult_up5",
            "interaction_down5","interaction_up5","adult_trunc_loss","int_trunc_loss","int_trunc_gain",
            "adult_F","adult_M")
  y <- scores[keep]
  for (mark in exposures) {
    ctrl <- paste0(mark,"_c")
    effect <- paste0(mark,"_d")
    y[[ctrl]] <- x[[ctrl]]
    y[[effect]] <- x[[effect]]
    y[[paste0(mark,"_flank")]] <- float32(x[[effect]]-x[[paste0(mark,"_df")]])
  }
  for (field in c("distal","ub_gain","ring_gain","atac_gain","atac_loss","visible","nref"))
    y[[field]] <- as.numeric(x[[field]])
  as.matrix(y)
}

# 3. Cross distinct signal definitions and developmental classes only in
# the combinations studied. Within a chromosome all sites have equal weight.
stratify <- function(x,groups,e,a) {
  scores <- trajectory_values(x,e,a,pools)
  age <- developmental_groups(x,scores,e,a)
  values <- region_measures(x,scores)
  stopifnot(all(is.finite(values)))
  out <- list()
  for (model in names(groups)) {
    labels <- names(groups[[model]])
    if (model!="main" && model %in% variants) labels <- setdiff(labels,"all")
    for (direction in names(age)) {
      if (direction %in% c("all","stable","adult30") && !model %in% c("main","distal","detected","repeat")) next
      if (direction=="all" && model %in% variants && model!="main") next
      for (label in labels) {
        i <- which(groups[[model]][[label]] & age[[direction]])
        if (!length(i)) next
        row <- data.frame(chrom=x$chrom[1],early=e,late=a,model,group=direction,signal=label,
                          tiles=length(i),dyads=sum(x$n[i]))
        out[[length(out)+1L]] <- data.frame(row,as.list(colSums(values[i,,drop=FALSE])))
      }
    }
  }
  dplyr::bind_rows(out)
}
analyse_chr <- function(chr) {
  x <- region_table(chr)
  groups <- alternative_groups(x)
  rows <- lapply(seq_len(nrow(age_folds)),function(i)
    stratify(x,groups,age_folds$early[i],age_folds$late[i]))
  cat(chr,nrow(x),"eligible windows,",sum(vapply(rows,nrow,0L)),"sums\n")
  dplyr::bind_rows(rows)
}
records <- parallel::mclapply(autosomes,analyse_chr,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(records,is.data.frame,TRUE))
if (length(failed)) stop(autosomes[failed[1]]," ",records[[failed[1]]])
totals <- dplyr::bind_rows(records)
saveRDS(totals,file.path(tables,"reach_totals.rds"))
write_precise(totals,file.path(tables,"reach_chrom.tsv.gz"))
cat(nrow(totals),"chromosome sums in",tables,"\n")
