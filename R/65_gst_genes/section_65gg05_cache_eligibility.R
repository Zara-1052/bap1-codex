# 65_gst_genes/section_65gg05_cache_eligibility.R
# Did another release of the DNA measurements explain the missing GST genes?
# Unit    A stored mC record, then one symbol with two separately selected DNA records.
# Inputs  January and April vM25 DMR calls, the two section 11 exports and 65gg03 assignments.
# Outputs 65_gst_genes/tables/GST_{cache_version_overlap.tsv,gene_cache_missing.tsv.gz},
#         cache_matches.tsv.gz, coord_definition_membership.tsv.gz,
#         independent_q_dedup_wrong_intervals.tsv and cache_summary.tsv.
# From research/R run
# Rscript 65_gst_genes/section_65gg05_cache_eligibility.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
cache <- read_lab("mecp2_gene_level_correlation.tsv")
coordinated_file <- read_lab("mecp2_coordinated_genes.tsv")
genes <- query_genes("assigned_genes.tsv.gz")
january_file <- file.path(modality,"old/DMR_Genes_CG/DMR_mc_control__mutant_20260121_172049.bed")
january <- read_bed(january_file) %>%
  rename(chr=Chromosome,start=Start,end=End,gene=Name) %>% mutate(chr=paste0("chr",chr))
april <- read_gene_tests("mc")
stopifnot(!anyDuplicated(cache$gene),!anyDuplicated(coordinated_file$gene))

# 1. Compare the signed changes, adjusted probabilities and pass/fail
# decisions. A symbol can appear more than once at different positions.
# Retain the first minimum-q occurrence under each requested key.
version <- function(d,label,by) {
  one <- representative(d,by)
  link <- left_join(cache,one[c(by,"mod_difference","dmr_qvalue")],
                    by=by,relationship="many-to-one",suffix=c("_cache","_source"))
  link$source <- label
  link$key <- paste(by,collapse=",")
  link$delta_error <- abs(link$mod_difference_cache-link$mod_difference_source)
  link$q_error <- abs(link$dmr_qvalue_cache-link$dmr_qvalue_source)
  # In the source, a missing source q compared as FALSE. Keep unmatched
  # rows visible. Every cached q value here is below 0.05.
  link$source_significant <- !is.na(link$dmr_qvalue_source) & link$dmr_qvalue_source<threshold
  link$same_q_call <- (link$dmr_qvalue_cache<threshold)==link$source_significant
  link
}
locus <- c("gene","chr","start","end")
matches <- bind_rows(version(january,"old_January","gene"),version(january,"old_January",locus),
                    version(april,"run5_April","gene"),version(april,"run5_April",locus))
releases <- matches %>% group_by(source,key) %>%
  summarise(cached_rows=n(),matched=sum(!is.na(mod_difference_source)),
    same_delta=sum(delta_error<1e-11,na.rm=TRUE),same_q=sum(q_error<1e-14,na.rm=TRUE),
    same_q_call=sum(same_q_call),median_delta_error=median(delta_error,na.rm=TRUE),
    max_delta_error=max(delta_error,na.rm=TRUE),.groups="drop")
print(releases)
write_precise(matches,file.path(gene_out,"cache_matches.tsv.gz"))
write_precise(releases,file.path(gene_out,"GST_cache_version_overlap.tsv"))

# 2. Ask which genes were exported, independently of their GST signal.
# For counts of coordinated genes the DNA-only population also includes
# genes with no assigned GST peak.
mc <- representative(april)
hmc <- representative(read_gene_tests("hmc"))
expected <- mc %>% filter(gene %in% genes$SYMBOL) %>% mutate(recorded_in_cache=gene %in% cache$gene)
print(with(expected,table(direction,recorded_in_cache)))
stopifnot(setequal(expected$gene[expected$dmr_qvalue<threshold],cache$gene))
write_precise(expected,file.path(gene_out,"GST_gene_cache_missing.tsv.gz"))
cols <- c(dmr_key,"dmr_qvalue","mod_difference")
pairs <- inner_join(mc[cols],hmc[cols],by="gene",relationship="one-to-one",
                    suffix=c("_mc","_hmc")) %>%
  mutate(coordinated=dmr_qvalue_mc<threshold & dmr_qvalue_hmc<threshold &
                     mod_difference_mc>0 & mod_difference_hmc<0,
         recorded=gene %in% coordinated_file$gene,
         adult_assigned_GST=gene %in% genes$SYMBOL,
         same_interval=chr_mc==chr_hmc & start_mc==start_hmc & end_mc==end_hmc)
wrong <- pairs %>% filter(!same_interval) %>% select(chr_mc,start_mc,end_mc,gene,chr_hmc,start_hmc,end_hmc)
counts <- pairs %>% count(coordinated,adult_assigned_GST,recorded,same_interval)
print(head(wrong))
print(counts)
stopifnot(nrow(pairs)==nrow(mc),all(pairs$recorded==(pairs$coordinated & pairs$adult_assigned_GST)))
write_precise(wrong,file.path(gene_out,"independent_q_dedup_wrong_intervals.tsv"))
write_precise(pairs,file.path(gene_out,"coord_definition_membership.tsv.gz"))
write_precise(counts,file.path(gene_out,"cache_summary.tsv"))
cat("Saved",nrow(matches),"cache checks and",nrow(pairs),"gene assignments in",gene_out,"\n")
