# 18_local_rna/section_18r_summit_cases.R
# Are individual increases aligned with a host gene, a new splice or neither?
# Unit    One exploratory RING1B gain summit and its 14 library observations
# Inputs  18b,c,g,h sites and annotations, 18d,e raw counts and factors, 10d adult gene estimates
# Outputs 18_local_rna/tables/summit_cases.tsv, summit_case_libraries.tsv and summit_selection.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18r_summit_cases.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
out <- "18_local_rna/tables"
panel <- readRDS(file.path(out,"membership.rds"))
sites <- read.delim(file.path(out,"per_site.tsv.gz"))
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
annotation <- read.delim(file.path(out,"local_annotation_M25.tsv.gz"))
junctions <- read.delim(file.path(out,"junctions_core_pooled.tsv.gz"))
genes <- read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv")
named <- c("Eomes","Sox11","Neurod6","Zic1","Sox2","Ebf1","Otx2","Tle4","Dach1","Nfia")

# 18r.1  Record every reason a summit was reviewed
# This combines named examples, recurrent detection and the eight largest
# distal count increases. The systematic denominator is all 144 primary gains.
gains <- panel %>% filter(early == 1,late == 1,group == "R_gain") %>%
  transmute(site_id = paste0("r",row),DNA,k4_d,k4_sep,atac_d,ring_d,down5,any_tss,exon,all_body) %>%
  left_join(sites,by = "site_id",relationship = "one-to-one")
top <- gains %>% filter(distal) %>% arrange(desc(effect_count)) %>% slice_head(n = 8)
selection <- gains %>% transmute(site_id,nearest_name,single_focal,mut_only_repeated,
  named_example = nearest_name %in% named,top_eight = site_id %in% top$site_id,
  reviewed = single_focal | mut_only_repeated | named_example | top_eight)
cases <- gains[selection$reviewed, ]
readr::write_tsv(selection,file.path(out,"summit_selection.tsv"),num_threads = 1)

# 18r.2  Assign an M25 host only when a single gene touches the 1 kb core
# Remove ID versions before linking the M10 model. Nearest gene names
# remain descriptive, including where a host has no M10 counterpart.
bodies <- annotation[annotation$kind == "gene", ]
hits <- findOverlaps(GRanges(cases$chrom,IRanges(cases$center-500+1,cases$center+500)),
                     GRanges(bodies$chrom,IRanges(bodies$start+1,bodies$end)))
parents <- data.frame(site_id = cases$site_id[queryHits(hits)],
     host_gene_id = sub("\\..*$","",bodies$gene_id[subjectHits(hits)]),
     host_strand = bodies$strand[subjectHits(hits)]) %>% add_count(site_id) %>% filter(n == 1) %>% dplyr::select(-n)
model <- genes %>% transmute(host_gene_id = gene_id_unversioned,host_M10_name = gene_symbol,
           host_baseMean = baseMean,host_log2FC = log2FoldChange,host_log2FC_lo = ci95_low_log2,
           host_log2FC_hi = ci95_high_log2)
missing_host <- anti_join(parents,model,by = "host_gene_id")
print(missing_host)
splice <- junctions %>% group_by(site_id) %>% summarise(junction_fragments_ctrl = sum(fragments_ctrl),
      junction_fragments_mut = sum(fragments_mut),novel_junction_fragments_ctrl = sum(fragments_ctrl[!known]),
      novel_junction_fragments_mut = sum(fragments_mut[!known]),.groups = "drop")
summary <- cases %>% left_join(parents,by = "site_id",relationship = "one-to-one") %>%
  left_join(model,by = "host_gene_id",relationship = "many-to-one") %>%
  left_join(splice,by = "site_id",relationship = "one-to-one") %>%
  dplyr::select(site_id,chrom,center,nearest_name,distal,core_context,genes_plus,genes_minus,DNA,k4_d,k4_sep,atac_d,
   ctrl_total_raw,mut_total_raw,ctrl_total_nlibs,mut_total_nlibs,ctrl_plus_raw,mut_plus_raw,ctrl_minus_raw,mut_minus_raw,
   ctrl_total_mean,mut_total_mean,effect_count,effect_log,effect_focal,effect_outward,effect_minus_step,effect_plus_step,
   mut_only_repeated,single_focal,candidate_both_focal,any_tss,exon,all_body,host_gene_id,host_strand,host_M10_name,
   host_baseMean,host_log2FC,host_log2FC_lo,host_log2FC_hi,junction_fragments_ctrl,junction_fragments_mut,
   novel_junction_fragments_ctrl,novel_junction_fragments_mut)
counts <- read.delim(file.path(out,"counts.tsv.gz")) %>% filter(site_id %in% cases$site_id) %>%
  left_join(meta,by = c("sample" = "public_name"),relationship = "many-to-one")
stopifnot(nrow(counts) == nrow(cases)*14L)
print(summary %>% dplyr::select(site_id,nearest_name,host_M10_name,ctrl_total_raw,mut_total_raw,host_log2FC))
readr::write_tsv(summary,file.path(out,"summit_cases.tsv"),num_threads = 1)
readr::write_tsv(counts,file.path(out,"summit_case_libraries.tsv"),num_threads = 1)
cat("Saved",nrow(summary),"reviewed summits and",nrow(counts),"library rows to",out,"\n")
