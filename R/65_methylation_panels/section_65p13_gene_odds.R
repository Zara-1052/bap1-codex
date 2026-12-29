# 65_methylation_panels/section_65p13_gene_odds.R
# Is reduced GST still associated with Polycomb at the assigned-gene level?
# Unit    One gene with both a gene-body label and at least one assigned peak.
# Inputs  65p02 all assigned peaks, 65p04 states, 65p01 unique symbols.
# Outputs 65_methylation_panels/tables/ gene_odds.tsv, gene_odds_unique.tsv,
#         assigned_gene_links.tsv.gz, assigned_gene_exclusions.tsv.gz,
#         and gene_odds_inputs.rds for the stratified calculations.
# From research/R run   Rscript 65_methylation_panels/section_65p13_gene_odds.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/autosome_resampling.R")
source("65_methylation_panels/polycomb_odds.R")
genes <- read_panel_file("dmr_states.rds")$gene_mc
assigned <- read_panel_file("mecp2_gene_level_all_assigned.tsv.gz")
single <- read_panel_file("cg_coordination_unique_symbols.tsv.gz")$gene
definitions <- c("section 30 broad (Rep+Pol+Biv)","section 30 strict (Rep+Pol)",
                 "section 30 H3K27me3 gene-body overlap")
outcomes <- c("nearest peak loss vs nearest below threshold","nearest peak gain vs nearest below threshold",
  "any loss only vs no significant peak","any loss (loss_only or both) vs no significant peak",
  "any gain (gain_only or both) vs no significant peak")

# 1. Only require a gene-body state and GST assignment. Section 65p03
# uses a different denominator because it requires a K119ub record and
# an unambiguous DNA locus. Keep these distinctions visible in the links.
status <- genes %>% transmute(gene,chr,start,end,chromatin_state,
    pc_broad=chromatin_state %in% polycomb,pc_strict=chromatin_state %in% polycomb[1:2],
    me3=H3K27me3,unique_symbol=gene %in% single)
missing <- bind_rows(
  transmute(anti_join(status,assigned,by="gene"),gene,reason="no GST assignment"),
  transmute(anti_join(assigned,status,by="gene"),gene,reason="no 5mC representative"))
print(table(missing$reason))
u <- inner_join(status,assigned,by="gene",relationship="one-to-one") %>%
  mutate(nearest_same_chr=chr==GST_peak_chr)
print(with(u,table(unique_symbol,nearest_same_chr)))
print(with(u,table(GST_nearest_direction,GST_any_direction)))
write_precise(missing,file.path(panel_dir,"assigned_gene_exclusions.tsv.gz"))
write_precise(u,file.path(panel_dir,"assigned_gene_links.tsv.gz"))

# 2. An assigned symbol with many peaks has more chances to show at
# least one call. Form quintiles on the complete joined population.
# A repeated boundary disappears, so inspect the actual number of strata.
bins <- quantile_group(u$mecp2_n_peaks,5L)
print(bins$boundary)
print(table(bins$id))
nearest_loss <- u$GST_nearest_direction=="loss"
comparator <- u$GST_nearest_direction=="below_threshold"
first <- odds_cells(nearest_loss,comparator,u$pc_broad)
print(colSums(first))
print(mh_estimate(first,bins$id)$terms)

# 3. Preserve both possible signs for a symbol with at least one loss
# and one gain. Only the loss-only contrast excludes these mixed records.
gene_contrasts <- function(d) {
  bins <- quantile_group(d$mecp2_n_peaks,5L)
  near <- d$GST_nearest_direction
  either <- d$GST_any_direction
  cases <- list(near=="loss",near=="gain",either=="loss_only",either %in% c("loss_only","both"),
                either %in% c("gain_only","both"))
  flags <- list(d$pc_broad,d$pc_strict,d$me3)
  results <- strata <- list()
  for (j in seq_along(flags)) for (i in seq_along(cases)) {
    comp <- if (i<=2L) near=="below_threshold" else either=="below_threshold"
    cells <- odds_cells(cases[[i]],comp,flags[[j]])
    n <- colSums(cells)
    fit <- mh_estimate(cells,bins$id)
    label <- paste(j,i,sep="_")
    results[[label]] <- data.frame(polycomb_definition=definitions[j],outcome=outcomes[i],
      case_polycomb=n[1],case_other=n[2],comp_polycomb=n[3],comp_other=n[4],
      pct_case_polycomb=100*n[1]/(n[1]+n[2]),pct_comp_polycomb=100*n[3]/(n[3]+n[4]),
      OR_fisher=sample_or(n),p_fisher=two_sided(n),OR_MH_by_n_assigned_peaks=fit$ratio)
    strata[[label]] <- fit$terms
  }
  list(genes=d$gene,bins=bins,statistics=bind_rows(results),strata=strata)
}
all_genes <- gene_contrasts(u)
unique_genes <- gene_contrasts(filter(u,unique_symbol))
print(all_genes$statistics[1:5,])
print(unique_genes$statistics[1:5,])
write_precise(all_genes$statistics,file.path(panel_dir,"gene_odds.tsv"))
write_precise(unique_genes$statistics,file.path(panel_dir,"gene_odds_unique.tsv"))
saveRDS(list(all=all_genes,unique=unique_genes),file.path(panel_dir,"gene_odds_inputs.rds"))
cat("Saved",nrow(u),"joined symbols and",sum(u$unique_symbol),"single-locus symbols in",panel_dir,"\n")
