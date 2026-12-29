# 65_gst_genes/section_65gg06_joint_assays.R
# Are GST gains enriched among genes gaining 5mCG and losing 5hmCG?
# Unit    One adult symbol within a named common measurement population.
# Inputs  65gg04 profiles, 65gg05 DNA and export membership,
#         65p03 paired unique-symbol gene records.
# Outputs 65_gst_genes/tables/{coordinated_GST_enrichment_revisions.tsv,
#         joint_assignments.tsv.gz,joint_exclusions.tsv}.
# From research/R run
# Rscript 65_gst_genes/section_65gg06_joint_assays.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
profiles <- query_genes("GST_gene_classes.tsv.gz")
symbols <- query_genes("coord_definition_membership.tsv.gz")
unique_interval <- read_panel_file("74_measured_gene_universe_corrected.tsv.gz")

# 1. Keep an untested entry distinct from measured evidence of no
# significant change. Only the historical master treats every omitted
# coordinated symbol as outside the coordinated group.
master <- left_join(profiles,symbols,by="gene",relationship="one-to-one") %>%
  mutate(recorded=coalesce(recorded,FALSE),
         old_gate=!is.na(mecp2_nearest_fdr) & !is.na(coordinated),
         both=coalesce(adult_assigned_GST,FALSE) & !is.na(coordinated),
         unique_pair=gene %in% unique_interval$gene)
excluded <- filter(master,both & !unique_pair)
print(with(master,table(old_gate,both,unique_pair)))
print(excluded %>% select(gene,coordinated,classes_any,same_interval))
stopifnot(!any(master$unique_pair & !master$both),
          all(master$coordinated[match(unique_interval$gene,master$gene)]==unique_interval$cg_coordination))
write_precise(excluded,file.path(gene_out,"joint_exclusions.tsv"))
write_precise(master %>% select(gene,legacy_classes,classes_any,classes_nearest,
     nearest_from_legacy_population,coordinated,recorded,both,old_gate,unique_pair),
     file.path(gene_out,"joint_assignments.tsv.gz"))

# 2. Rows are GST gain versus remaining tests. Columns are coordinated
# DNA versus the rest. Any gain includes genes with peaks of both signs.
# Fisher intervals describe the observed genes given fixed margins.
association <- function(data,population,status,outcome) {
  gain <- data[[status]] %in% c("up_only","both")
  coord <- data[[outcome]]
  stopifnot(!anyNA(coord),!anyNA(data[[status]]))
  a <- sum(gain & coord)
  b <- sum(gain & !coord)
  c <- sum(!gain & coord)
  d <- sum(!gain & !coord)
  odds <- gst_odds(a,b,c,d)
  data.frame(population,GST_definition=status,coord_definition=outcome,
      GST_up_coord=a,GST_up_other=b,GST_other_coord=c,GST_other_other=d,n=a+b+c+d,
      OR=odds$OR,CI_low=odds$CI_low,CI_high=odds$CI_high,Fisher_p=odds$fisher_p)
}
current <- association(filter(master,unique_pair),"unique_paired_nearest",
                       "classes_nearest","coordinated")
print(current)

# 3. The earlier audit first widened the GST table, then removed
# ambiguous DNA symbols separately. Show both eligible populations.
results <- bind_rows(
   association(master,"legacy_master","legacy_classes","recorded"),
   association(filter(master,old_gate),"both_assays_original_GST_table",
               "nearest_from_legacy_population","recorded"),
   association(filter(master,both),"both_assays_all_GST_current","classes_nearest","coordinated"),
   association(filter(master,both),"both_assays_all_GST_any_up","classes_any","coordinated"),
   current,association(filter(master,unique_pair),"unique_paired_any","classes_any","coordinated"))
print(results %>% select(population,n,GST_up_coord,GST_up_other,OR,CI_low,CI_high))
write_precise(results,file.path(gene_out,"coordinated_GST_enrichment_revisions.tsv"))
cat("Saved six gene populations and",nrow(excluded),"ambiguous symbols in",gene_out,"\n")
