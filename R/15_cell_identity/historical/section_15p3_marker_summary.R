# 15_cell_identity/historical/section_15p3_marker_summary.R
# Historical comparison. Why can a marker set with unchanged expression cross the BH cutoff?
# Unit    One gene by group, then one panel in a 105-test age and covariate family
# Inputs  15d Sepp age totals, 15e single-gene estimates, 15p–p2 membership and fits
# Outputs 15_cell_identity/historical/{earlier_sepp_focus,marker_results,bh_order,bh_changes}.tsv
# From research/R in cleave run   Rscript 15_cell_identity/historical/section_15p3_marker_summary.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "15_cell_identity/tables"
out <- "15_cell_identity/historical"
ages <- read.delim(file.path(tables,"sepp_focus.tsv"),check.names=FALSE)
impact <- read.delim(file.path(out,"focus_denominators.tsv"))
members <- read.delim(file.path(out,"panel_members.tsv.gz"))
fits <- read.delim(file.path(out,"panel_fits.tsv"))
context <- read.delim(file.path(tables,"gene_context.tsv.gz"),na.strings="")
labels <- c("Eomes","Hcrtr2","Dnmt1")

# 15p3.1  Retain the named classes and restore the earlier denominator
# Only the unassigned column was dropped. No UMI moved from a named
# class to another. The all-UBC total repeats the subtype counts.
key <- c("stage","symbol")
stopifnot(!anyDuplicated(ages[key]),!anyDuplicated(impact[key]))
original <- ages %>% left_join(select(impact,all_of(key),earlier),by=key,relationship="one-to-one")
stopifnot(all(original$total-original$nan==original$earlier))
original$total <- original$earlier
original <- select(original,-nan,-earlier)
print(filter(original,symbol=="Eomes") %>% select(stage,GC,UBC,total))
write_precise(original,file.path(out,"earlier_sepp_focus.tsv"))

# 15p3.2  Count the single-gene responses in each panel
# These per-gene effects came from DESeq2. A composite panel contrast
# does not itself name any single gene and has a zero member count.
panel_summary <- function(version,stage,panel) {
  d <- members[members$version==version & members$panel==panel,]
  genes <- if (panel %in% labels) panel else d$gene
  j <- match(genes,context$gene)
  stopifnot(!anyNA(j))
  delta <- context[[paste0(stage,"_log2FoldChange")]][j]
  q <- context[[paste0(stage,"_padj")]][j]
  data.frame(version,stage,panel,n=length(genes),n_down=sum(delta<0,na.rm=TRUE),
    n_up=sum(delta>0,na.rm=TRUE),n_missing=sum(is.na(delta)),
    n_down05=sum(delta<0 & q<.05,na.rm=TRUE),n_up05=sum(delta>0 & q<.05,na.rm=TRUE),
    med=if (length(delta)) median(delta,na.rm=TRUE) else NA_real_,
    frac_min=if (nrow(d)) min(d$frac) else NA_real_,
    frac_max=if (nrow(d)) max(d$frac) else NA_real_)
}
sets <- distinct(fits,version,stage,panel)
counts <- bind_rows(Map(panel_summary,sets$version,sets$stage,sets$panel))
summary_table <- left_join(fits,counts,by=c("version","stage","panel"),relationship="many-to-one")
write_precise(summary_table,file.path(out,"marker_results.tsv"))

# 15p3.3  Trace the rank responsible for each adjusted P value
# BH assigns each row the smallest scaled P at or beyond that rank.
# Sorting by the label within a tie locates an example contributor
# deterministically. Its identity need not be unique.
ordered <- summary_table %>%
  group_by(version,stage,adjust) %>% arrange(p,panel,.by_group=TRUE) %>%
  mutate(rank=row_number(),scaled=p*tests/rank,from_here=rev(cummin(rev(scaled))),
         q_rebuilt=pmin(from_here,1),supporting_rank=match(from_here,scaled),
         supporting_panel=panel[supporting_rank]) %>%
  ungroup()
stopifnot(max(abs(ordered$q-ordered$q_rebuilt))<1e-12,
          all(ordered$supporting_rank>=ordered$rank))
print(as.data.frame(filter(ordered,panel %in% c("Choroid_20","Sepp_later_subtype"),
      stage=="adult",adjust) %>% select(version,panel,p,rank,supporting_rank,supporting_panel,q)))
write_precise(ordered,file.path(out,"bh_order.tsv"))
changes <- read.delim(file.path(out,"panel_impact.tsv")) %>%
  group_by(stage,adjust) %>% summarise(tests=n(),earlier=sum(called_earlier),
      corrected=sum(called_corrected),changed_scores=sum(abs(delta_change)>1e-12),
      changed_q=sum(abs(q_change)>1e-12),sign_changes=sum(sign_changed),
      newly_significant=sum(!called_earlier & called_corrected),
      no_longer_significant=sum(called_earlier & !called_corrected),.groups="drop")
print(changes)
write_precise(changes,file.path(out,"bh_changes.tsv"))
cat("Saved earlier age totals, gene directions and BH ranks in",out,"\n")
