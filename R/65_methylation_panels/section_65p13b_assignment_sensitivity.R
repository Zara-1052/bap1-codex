# 65_methylation_panels/section_65p13b_assignment_sensitivity.R
# Does the loss comparison depend on how nearest GST peaks were assigned?
# Unit    A gene-body state with at least one assigned GST peak.
# Inputs  65p02 ties, 65p13 state-and-assignment universe, 66q1 transcript spans.
# Outputs 65_methylation_panels/tables/ nearest_state_changes.tsv,
#         assignment_versions.tsv and nearest_state_diagnostics.tsv.gz.
# From research/R run
# Rscript 65_methylation_panels/section_65p13b_assignment_sensitivity.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/autosome_resampling.R")
source("65_methylation_panels/polycomb_odds.R")
states <- read_panel_file("assigned_gene_links.tsv.gz")
ties <- read_panel_file("nearest_candidates.tsv.gz")
raw <- gst_input()
stopifnot(!is.unsorted(raw$FDR))
cat(nrow(states),"GST and state symbols. The joint DNA analysis in 65p03 also requires K119ub.\n")

# 1. The original order sorts by FDR. A first-row tie therefore favors
# the more significant peak. Repeat with leftmost genomic position and
# retain the assigned transcript span as well as the GST peak itself.
ties <- ties %>% mutate(call=case_when(FDR>=alpha ~ "below_threshold",Fold>0 ~ "gain",
                                      Fold<0 ~ "loss",TRUE ~ "zero"))
by_position <- ties %>% arrange(Chr,Start,End) %>% group_by(gene) %>%
  summarise(n_tied=n(),mixed=n_distinct(call)>1,position=first(input_row),
            first_call=call[chosen],position_call=first(call),.groups="drop")
d <- inner_join(states,by_position,by="gene",relationship="one-to-one")
stopifnot(identical(d$gene,states$gene),identical(d$first_call,d$GST_nearest_direction))
pick <- raw[d$position,]
stopifnot(identical(pick$SYMBOL,d$gene))
d <- d %>% mutate(transcript_chr=pick$Chr,transcript_start=pick$geneStart,transcript_end=pick$geneEnd,
    transcript_aligned=chr==transcript_chr & start<transcript_end & end>=transcript_start,
    peak_overlaps=chr==pick$Chr & start<pick$End & end>=pick$Start,
    position_changed=first_call!=position_call)
print(with(d,table(first_call,position_call)))
print(with(d,table(unique_symbol,transcript_aligned)))
diagnostic <- d %>% select(gene,chr,start,end,unique_symbol,nearest_same_chr,
    transcript_chr,transcript_start,transcript_end,transcript_aligned,peak_overlaps,position,n_tied,mixed,
    first_call,position_call,position_changed,pc_broad)
write_precise(diagnostic,file.path(panel_dir,"nearest_state_diagnostics.tsv.gz"))
write_precise(filter(diagnostic,position_changed | !transcript_aligned | !nearest_same_chr),
              file.path(panel_dir,"nearest_state_changes.tsv"))

# 2. Fix the comparison group under each definition and re-form
# assignment strata within its own eligible population. Require physical
# overlap only as a sensitivity to the meaning of peak assignment.
# In the direct subset, the position-selected nearest peak must overlap.
# The any-loss status still refers to all assigned peaks of those genes.
loss_summary <- function(d,version,rule) {
  nearest <- switch(rule,input=d$first_call,position=d$position_call,any=d$GST_any_direction)
  gain <- if (rule=="any") c("gain_only","both") else "gain"
  loss <- if (rule=="any") c("loss_only","both") else "loss"
  cells <- odds_cells(nearest %in% loss,nearest=="below_threshold",d$pc_broad)
  counts <- colSums(cells)
  bins <- quantile_group(d$mecp2_n_peaks,5L)
  result <- mh_estimate(cells,bins$id)
  data.frame(version,rule,genes=nrow(d),ties=sum(d$n_tied>1),mixed=sum(d$mixed),
    n_gain=sum(nearest %in% gain),n_loss=sum(nearest %in% loss),n_below=sum(nearest=="below_threshold"),
    loss_pc=counts[1],loss_other=counts[2],control_pc=counts[3],control_other=counts[4],
    OR=sample_or(counts),p=two_sided(counts),MH=result$ratio)
}
all <- loss_summary(d,"all","input")
print(all)
groups <- list(all=d,unique=filter(d,unique_symbol),aligned=filter(d,unique_symbol,transcript_aligned),
      direct=filter(d,unique_symbol,transcript_aligned,peak_overlaps))
results <- bind_rows(lapply(names(groups),function(name) {
   bind_rows(lapply(c("input","position","any"),function(rule) loss_summary(groups[[name]],name,rule)))
}))
print(results)
write_precise(results,file.path(panel_dir,"assignment_versions.tsv"))
cat("Saved tie, transcript and position sensitivities in",panel_dir,"\n")
