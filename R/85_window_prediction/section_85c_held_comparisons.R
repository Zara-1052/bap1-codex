# 85_window_prediction/section_85c_held_comparisons.R
# Can baseline CpG and H3K36me2 explain the DNA response on other chromosomes?
# Unit: one window selected by a sex-balanced screening pair at each age,
#       with two separately held adult mutant minus control responses.
# Inputs: 85b context_input.rds, 45a library roster.
# Outputs: 85_window_prediction/tables/{models.rds,context_terms.tsv,
#          screen_membership.tsv.gz,screen_offsets.tsv,screen_support.tsv}
# Working directory: research/R
# Rscript 85_window_prediction/section_85c_held_comparisons.R

suppressPackageStartupMessages(library(dplyr))
source("85_window_prediction/held_windows.R")
sites <- study_inputs()
pools <- read.delim("45_acquisition/tables/libraries.tsv")
data.table::setDTthreads(1L)

# 1. A screen uses the control pools with the indicated P12 suffix
# and adult batch. Training and evaluation use opposite sexes in the
# remaining adult batch. Inspect all control and mutant identities.
offsets <- bind_rows(lapply(1:2,function(screen) {
  fold <- screen-1L
  calibration <- c(0L,2L,8L,10L)+fold
  test <- c(9L,13L,11L,15L)-fold
  stopifnot(!length(intersect(calibration,test)),all(pools$offset==0:15))
  data.frame(screen,role=rep(c("screen","female","male"),c(4L,2L,2L)),
             pools[c(calibration,test)+1L, ])
}))
print(offsets)
write_precise(offsets,file.path(window_tables,"screen_offsets.tsv"))
first <- one_screen(sites,1L)
print(head(select(first,site,chrom,start,arm,normal_core_T0,normal_core_T8,core_F,outer_F,shape_F)))

# 2. The five-variable model asks if reference CpG content and normal
# K36me2 are enough. For the larger control models use only the two
# screening controls per age, despite having all sixteen columns on disk.
marks <- function(age,assays,measure) unlist(lapply(chromatin_bands,function(z)
    paste(z,age,assays,measure,sep="_")),use.names=FALSE)
sequence <- c("oe","log_nref","gc","visible","exon_bp","coding_body_bp","repeats_bp","log_tss","log_cgi")
normal <- c("d4","d8","d14","P7","P60","cre_P07_diff","cre_P14_diff","cre_P63_mature")
early <- c("k4_12_ref",marks("P12",c("ac","ub","k27"),"C"))
reference <- marks("adult",c("ac","ub","k4","k27","atac","z","ring"),"C")
dna <- unlist(lapply(c("T0","T8","H0","H8"),function(k) paste0("normal_",dna_bands,"_",k)))
k36 <- marks("adult","k36me2","C")
cpg <- c("oe","gc","log_nref")
without_k36 <- c(sequence,dna,early,normal,reference)
baseline <- c(without_k36,k36)
print(first[1:4,c(cpg,k36)])
print(colSums(is.na(first[normal])))

# 3. Add measured responses in stages. Changes in H3K4me3 and RING1B
# also define the KR label. Predictive improvement cannot order events.
young <- marks("P12",c("ac","ub","k27"),"D")
ub <- marks("adult","ub","D")
markers <- marks("adult",c("k4","ring"),"D")
activity <- marks("adult",c("atac","ac"),"D")
other <- marks("adult",c("z","k27","k36me2"),"D")
extended <- c(baseline,young,ub)
models <- list(cpg_k36=c(cpg,k36),DNA=dna,DNA_cpg_k36=c(dna,cpg,k36),
     early_only=c(sequence,normal,early),control_noK36=without_k36,control=baseline,
     control_early=c(baseline,young),control_both_U=c(baseline,ub,marks("P12","ub","D")),
     early_U=extended,plus_KR=c(extended,markers),plus_activity=c(extended,activity),
     all_except_KR=c(extended,activity,other),all_except_activity=c(extended,markers,other),
     all=c(extended,activity,markers,other))
fields <- unique(unlist(models))
stopifnot(all(fields %in% names(first)),!any(vapply(models,anyDuplicated,1L)>0L),
          !any(grepl("^((core|mid|outer)_[TH][0-9]+)|(_F|_M)$",fields)))
terms <- data.frame(model=names(models),terms=vapply(models,paste,"",collapse=","),row.names=NULL)
print(lengths(models))
saveRDS(models,file.path(window_tables,"models.rds"))
write_precise(terms,file.path(window_tables,"context_terms.tsv"))

# 4. Record which rows contribute to each chromosome test. Keep the
# missing atlas values for the boosted trees to handle. The restricted
# training set removes KR, Ac and the overlap group, leaving other.
members <- summaries <- list()
for (screen in 1:2) {
  x <- one_screen(sites,screen)
  members[[screen]] <- data.frame(screen,x[c(cohort_keys,dna,"core_F","core_M","shape_F","shape_M")])
  for (block in 0:4) {
    mask <- training_masks(x,block)
    summaries[[paste(screen,block)]] <- data.frame(screen,block,adult_batch=3L-screen,
             total=nrow(x),train=sum(mask$all),other=sum(mask$other),test=sum(mask$held),
             high_ub=sum(mask$held & x$Ub_hi),held=paste(unique(x$chrom[mask$held]),collapse=","))
  }
}
support <- bind_rows(summaries)
print(support)
write_precise(bind_rows(members),file.path(window_tables,"screen_membership.tsv.gz"))
write_precise(support,file.path(window_tables,"screen_support.tsv"))
cat(length(models),"models plus",length(unmarked_models),"training restrictions in",window_tables,"\n")
