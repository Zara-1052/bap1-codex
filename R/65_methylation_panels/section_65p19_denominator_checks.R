# 65_methylation_panels/section_65p19_denominator_checks.R
# Which percentages, labels and comparisons change with the denominator?
# Unit    A stated proportion, effect or count with its contributing population.
# Inputs  65p04–17 interval, peak, gene, assignment and display summaries.
# Outputs 65_methylation_panels/tables/ reporting_{genes,peaks,classes,signal,
#         changes}.tsv and tied_peak_changes.tsv.gz.
# From research/R run
# Rscript 65_methylation_panels/section_65p19_denominator_checks.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
get_table <- function(name) read_panel_file(paste0(name,".tsv"))
states <- get_table("states_all")
converted <- get_table("states_bed")
g <- read_panel_file("gst_states.rds")
links <- read_panel_file("promoter_links.tsv.gz")
assigned <- read_panel_file("assigned_gene_links.tsv.gz")
scatter <- read_panel_file("scatter_genes.tsv.gz")
gene_stats <- get_table("scatter_correlations")
scores <- read_panel_file("control_measures.rds")$k27me3
groups <- read_panel_file("signal_groups.rds")[[1]]
directions <- get_table("pool_contrasts")

# 1. Keep the sections 03–07 selection, the locus-paired analysis,
# and the assigned-gene universe distinct. The scattered genes must
# also have a measurable hydroxymethylated share in 66t3.
dna <- read_panel_file("cg_coordination_interval_calls.tsv.gz")
nonunique <- !dna$symbol_is_unique
both <- dna$mc_q<alpha & dna$hmc_q<alpha
numbers <- data.frame(quantity=c("tested intervals","ambiguous interval records","called both",
     "coordinated called intervals","called reverse intervals","assigned genes with state",
     "jointly mapped with finite ratios","omitted by ratio eligibility","other chromosome",
     "promoter mismatch","recovered missing promoter","changed own-state record"),
  n=c(nrow(dna),sum(nonunique),sum(both),sum(dna$cg_coordination),sum(dna$cg_reverse),
      nrow(assigned),nrow(scatter),sum(!assigned$gene %in% scatter$gene),
      sum(!assigned$nearest_same_chr),sum(links$mismatch),sum(links$missing_old & !links$missing_own),
      sum(links$state_change)))
print(numbers)
write_precise(numbers,file.path(panel_dir,"reporting_genes.tsv"))
print(directions %>% group_by(kind) %>% summarise(min_gap=min(imbalance_pp),max_gap=max(imbalance_pp)))
print(gene_stats %>% filter(universe=="all") %>% transmute(mark,rho_pooled,rho_mc_dots_only,
         rho_hmc_dots_only,opposite=sign(rho_mc_dots_only)!=sign(rho_hmc_dots_only)))

# 2. A state can be enriched among losses without most losses having
# that state. Reverse the denominator explicitly. The "Polycomb" state
# alone and the broader group have different mean folds and medians.
loss <- g$mecp2_class=="MeCP2 Down"
gain <- g$mecp2_class=="MeCP2 Up"
ns <- !loss & !gain
peak_groups <- list(all=rep(TRUE,nrow(g)),broad=g$pc_broad,broad_unselected=g$pc_broad & ns,
         broad_called=g$pc_broad & !ns,broad_excluding_up=g$pc_broad & !gain,
         broad_bed=g$bed_state %in% polycomb,distal_polycomb=g$chromatin_state=="Polycomb",
         unmarked=g$chromatin_state=="Unmarked",unmarked_unselected=g$chromatin_state=="Unmarked" & ns,
         active_enhancer=g$chromatin_state=="Active_Enhancer",wider=g$width!=401L)
peak_report <- bind_rows(lapply(names(peak_groups),function(name) {
  include <- peak_groups[[name]]
  data.frame(group=name,n=sum(include),down=sum(loss & include),up=sum(gain & include),
     below=sum(ns & include),pct_down=100*mean(loss[include]),pct_among_losses=100*mean(include[loss]),
     median_conc=median(g$Conc[include]),mean_log2_fold=mean(g$Fold[include]))
}))
print(peak_report)
write_precise(peak_report,file.path(panel_dir,"reporting_peaks.tsv"))

# 3. Count all places where a change in coordinate convention has an
# effect. Keep the interval, direction and denominator together.
coordinates <- states %>% select(unit,mark,chromatin_state,n_tested,n_sig_up,n_sig_down,
                                 mean_diff_pp_all,pct_sig_up_of_tested,pct_sig_down_of_tested)
keys <- c("unit","mark","chromatin_state")
corrections <- inner_join(coordinates,converted[names(coordinates)],by=keys,
     relationship="one-to-one",suffix=c("_old","_bed")) %>%
  filter(n_tested_old!=n_tested_bed | n_sig_up_old!=n_sig_up_bed | n_sig_down_old!=n_sig_down_bed)
print(corrections)
write_precise(corrections,file.path(panel_dir,"reporting_classes.tsv"))

# 4. Is the gradient monotone? Tied values inherit the initial order of
# the peaks. That order is increasing FDR, so the first bin can acquire
# extra significant records even with no signal difference.
gradient <- get_table("signal_order") %>% filter(window=="peak interval") %>%
  group_by(version) %>% arrange(decile,.by_group=TRUE) %>%
  mutate(down_falls=pct_down<lag(pct_down),up_rises=pct_up>lag(pct_up)) %>% ungroup()
changes <- data.frame(row=g$input_row,chr=g$chr,start=g$start,end=g$end,FDR=g$FDR,
    class=g$mecp2_class,signal=scores$mean,input=groups$input,genomic=groups$genomic,
    unsplit=groups$unsplit) %>% filter(input!=genomic)
print(gradient %>% select(version,decile,n,pct_down,pct_up,down_falls,up_rises))
print(with(changes,table(input,genomic,class)))
write_precise(gradient,file.path(panel_dir,"reporting_signal.tsv"))
write_precise(changes,file.path(panel_dir,"tied_peak_changes.tsv.gz"))

# 5. Give each presence rule an explicit numerator and denominator.
# In particular, "share among significant" and "share among tested"
# are different estimands even with the same numerator.
shares <- states %>% filter(mark=="5mC",chromatin_state %in% state_order[1:2]) %>%
  transmute(unit,chromatin_state,contrast=if_else(chromatin_state==state_order[1],"gain","loss"),
      n_tested,n_called=n_sig_up+n_sig_down,n_direction=if_else(contrast=="gain",n_sig_up,n_sig_down),
      pct_called=100*n_direction/n_called,pct_tested=100*n_direction/n_tested,mean_diff_pp_all)
print(shares)
write_precise(shares,file.path(panel_dir,"reporting_changes.tsv"))
cat("Saved unit, location, selection and tie diagnostics in",panel_dir,"\n")
