# 54_tissue/section_54r_later_fragments.R
# Does the retention deficit persist on new fragments at higher stringency?
# Unit: a pUC19 or lambda fragment within one sorted Gu library.
# Inputs: 54e run order, 54f calls, the plasmid sequence and 53d scores.
# Outputs: 54_tissue/review/{heldout_qc.tsv,heldout.tsv.gz,quarter_sites.tsv.gz,
# fragment_resamples.tsv.gz,fragment_counts.tsv.gz}
# Working directory: research/R
# Rscript 54_tissue/section_54r_later_fragments.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/formats.R")
source("54_tissue/control_placements.R")
source("54_tissue/control_filters.R")
source("54_tissue/plasmid_scores.R")
root <- "54_tissue/review"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
ref <- control_reference(file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa"))
scores <- readRDS("53_sequence/tables/profiles.rds")
libraries <- read.delim("54_tissue/tables/gu_roster.tsv") %>% filter(material=="neurons")
blocks <- list(quarter=c("prefix","quarter"),heldout=c("half","last_quarter"))
seed <- 7630L
np <- reticulate::import("numpy",convert=FALSE)
generator <- np$random$default_rng(seed)
data.table::setDTthreads(1L)
stopifnot(nrow(libraries)==8L)

# 1. Deduplicate over all four blocks before separating them. A
# fragment whose endpoints were already seen early cannot supply a
# later observation. The earlier comparison uses Q20 with 10-base
# margins. The later data require Q30 and 15 bases at both ends.
read_blocks <- function(run) {
  calls <- lapply(unlist(blocks,use.names=FALSE),function(block) {
    file <- file.path("54_tissue/calls",paste0(run,"_",block,".rds"))
    data.frame(readRDS(file)$calls,block)
  })
  mark_control_duplicates(bind_rows(calls))
}
example <- read_blocks(libraries$run[1])
print(example[,.(observations=.N,duplicates=sum(duplicate)),by=block])
later <- keep_control_calls(example[block %in% blocks$heldout],"strict")
print(head(later[name=="plasmid_puc19c" & cg==1]))

# 2. A simple mixture of completely protected and completely
# unprotected molecules would give few mixed fragments. Count
# fragments with at least ten measured CGs and both calls.
fragment_totals <- function(calls) {
  x <- calls[cg==1,.(calls=.N,kept=sum(retained)),by=.(name,spot)]
  data.table::setorder(x,name,spot)
  x[,eligible:=calls>=10L]
  x[,mixed:=eligible & kept>0L & kept<calls]
  as.data.frame(x)
}

# 3. Resample fragments with replacement within library and control.
# Reuse the recorded PCG64 generator, processing 20 batches of 100.
# Every repeated fragment contributes its full numerator and denominator.
resample_control <- function(x) {
  n <- nrow(x)
  reps <- lapply(1:20,function(batch) {
    draw <- array_from_file(generator$integers(n,size=reticulate::tuple(100L,n)))+1L
    stopifnot(identical(dim(draw),c(100L,n)),all(draw>=1L & draw<=n))
    calls <- rowSums(matrix(x$calls[draw],nrow=100L))
    kept <- rowSums(matrix(x$kept[draw],nrow=100L))
    data.frame(batch,draw=1:100,calls,kept,pct=kept/calls*100)
  })
  bind_rows(reps)
}
summaries <- counts <- draws <- positions <- list()
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i, ]
  run <- sample$run
  raw <- read_blocks(run)
  for (subset in names(blocks)) {
    rule <- if (subset=="heldout") "strict" else "main"
    calls <- keep_control_calls(raw[block %in% blocks[[subset]]],rule)
    fragments <- fragment_totals(calls)
    counts[[paste(run,subset)]] <- data.frame(run,subset,fragments)
    for (name in c("phage_lambda","plasmid_puc19c")) {
      selected <- fragments[fragments$name==name, ]
      stopifnot(nrow(selected)>0L)
      simulated <- resample_control(selected)
      limits <- quantile(simulated$pct,c(.025,.975),names=FALSE,type=7)
      key <- paste(run,subset,name)
      draws[[key]] <- data.frame(run,subset,name,simulated)
      summaries[[key]] <- data.frame(genotype=sample$genotype,run,subset,name,
        spots=nrow(selected),calls=sum(selected$calls),kept=sum(selected$kept),
        pct=100*sum(selected$kept)/sum(selected$calls),eligible=sum(selected$eligible),
        mixed=sum(selected$mixed),lo=limits[1],hi=limits[2])
    }

    # 4. Retain exact per-strand counts for transfer to independent
    # mouse measurements. A site is distinct on the two orientations.
    plasmid <- calls[name=="plasmid_puc19c" & cg==1,.(kept=sum(retained),opportunities=.N),
                     by=.(dyad,pos0,reverse)]
    annotated <- score_plasmid(as.data.frame(plasmid),ref,scores) %>%
      select(dyad,pos0,reverse,context,dyad_context,TM,kept,opportunities)
    positions[[paste(run,subset)]] <- data.frame(annotated,sample[c("run","genotype","material","rep")],
                                                subset,row.names=NULL)
  }
  cat(run,"checked early and held-out control fragments\n")
}
qc <- bind_rows(summaries)
site_counts <- bind_rows(positions)
print(qc %>% filter(name=="plasmid_puc19c") %>% group_by(subset) %>%
  summarise(fragments=sum(spots),eligible_total=sum(eligible),mixed_total=sum(mixed),
            total=sum(calls),retained=sum(kept),low=min(pct),high=max(pct)))
write_precise(qc,file.path(root,"heldout_qc.tsv"))
write_precise(bind_rows(counts),file.path(root,"fragment_counts.tsv.gz"))
write_precise(bind_rows(draws),file.path(root,"fragment_resamples.tsv.gz"))
write_precise(filter(site_counts,subset=="quarter") %>% select(-subset),file.path(root,"quarter_sites.tsv.gz"))
write_precise(filter(site_counts,subset=="heldout") %>% select(-subset),file.path(root,"heldout.tsv.gz"))
cat("Saved fragment totals, bootstrap draws and site counts in",root,"\n")
