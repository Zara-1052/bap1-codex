# 54_tissue/section_54i_compare_aligners.R
# Does the independent Bismark caller give the same protected bases?
# Unit: one observed position and read cycle per WT1 spot, before filtering.
# Inputs: full archived WT1 Bismark BAMs, 54f calls and 54h candidate realignment.
# Outputs: 54_tissue/tables/bismark_2_{reports,same,alternative,calls,unmatched,
# candidate_agreement}.tsv or .tsv.gz for call-level data.
# Working directory: research/R
# Rscript 54_tissue/section_54i_compare_aligners.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/geo_records.R")
source("54_tissue/bismark_calls.R")
source("54_tissue/control_filters.R")
tables <- "54_tissue/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
retained <- file.path(work,"retained/sequence/bismark")
replay <- "54_tissue/bismark/candidate"
runs <- unique(read.delim(file.path(tables,"gu_prefix_first.tsv"))$run)
samtools <- Sys.getenv("BAP1_SAMTOOLS","samtools")
data.table::setDTthreads(1L)
keys <- c("name","spot","mate","cycle","pos0")

# 1. Parse all calls from the full Bismark BAM. Independently align
# the candidates surviving on disk. Compare all prefilter CG bases
# within that candidate list. Deduplication can change after subsetting.
compare_wt <- function(run) {
  full <- bismark_records(run,file.path(retained,run),samtools)
  smaller <- bismark_records(run,file.path(replay,run),samtools)
  raw <- readRDS(file.path("54_tissue/calls",paste0(run,"_prefix.rds")))
  stopifnot(full$total==2000000L,smaller$total==nrow(raw$fragments))
  eligible <- full$calls[spot %in% raw$fragments$spot]
  checks <- full_join(as.data.frame(eligible),as.data.frame(smaller$calls),by=keys,
                      relationship="one-to-one",suffix=c("_original","_fresh"))
  for (v in c("retained","phred","reverse","start","length","offset"))
    if (!all(checks[[paste0(v,"_original")]]==checks[[paste0(v,"_fresh")]]))
      stop("Candidate alignment differs in ",run," ",v)
  candidate_agreement <- data.frame(run,pairs_used=smaller$total,all_pairs=full$total,
      shared=nrow(checks),beyond_candidates=nrow(full$calls)-nrow(checks),
      duplicate_changed=sum(checks$duplicate_original!=checks$duplicate_fresh))

  # 2. The alignments need not agree on eligibility. Join by all five
  # identifiers so a change of position appears as two unmatched calls.
  custom <- mark_control_duplicates(raw$calls)
  bismark <- full$calls
  same <- full_join(as.data.frame(custom[cg==1]),as.data.frame(bismark),by=keys,
                   suffix=c("_custom","_bismark"),relationship="one-to-one") %>%
    mutate(status=case_when(is.na(retained_custom)~"right_only",is.na(retained_bismark)~"left_only",TRUE~"both"))
  common <- filter(same,status=="both")
  stopifnot(all(common$retained_custom==common$retained_bismark),all(common$phred_custom==common$phred_bismark),
            all(common$reverse_custom==common$reverse_bismark))
  membership <- same %>% group_by(name,status) %>%
    summarise(spots=n_distinct(spot),raw_cg=n(),.groups="drop") %>% mutate(run=run)

  # 3. Impose the same end, duplicate, overlap and quality filters on
  # each aligner's own eligible fragments before computing fractions.
  filtered <- function(x,label) {
    control_counts(keep_control_calls(x)) %>% filter(cg==1) %>%
        mutate(run=run,method_name=label,method="main")
  }
  alternative <- bind_rows(filtered(custom,"custom"),filtered(bismark,"Bismark"))
  print(alternative)
  print(candidate_agreement)
  list(reports=full$report,same=membership,alternative=alternative,calls=data.frame(bismark,run),
    unmatched=filter(same,status!="both") %>% mutate(run=run),candidate_agreement=candidate_agreement)
}
by_run <- lapply(runs,compare_wt)
for (name in names(by_run[[1]])) {
  out <- bind_rows(lapply(by_run,"[[",name))
  suffix <- if (name %in% c("calls","unmatched")) ".tsv.gz" else ".tsv"
  write_precise(out,file.path(tables,paste0("bismark_2_",name,suffix)))
  cat(name,nrow(out),"rows in",tables,"\n")
}
