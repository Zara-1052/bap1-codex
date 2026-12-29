# 65_methylation_panels/section_65p01_pair_intervals.R
# Do the two modification changes belong to the same gene interval?
# Unit    One tested adult vM25 interval, with a separate row for each locus.
# Inputs  65m01 paired BED rows and 06e minimum-q gene representatives.
# Outputs 65_methylation_panels/tables/{cg_coordination_interval_calls,
#         cg_coordination_unique_symbols}.tsv.gz, cg_multilocus_symbols.tsv
#         and representative_changes.tsv.
# From research/R run   Rscript 65_methylation_panels/section_65p01_pair_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
dir.create(panel_dir,recursive=TRUE,showWarnings=FALSE)
tested <- readRDS(file.path(tables,"tested.rds"))$genes
minimum_q <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
key <- c("chrom","start","end","gene")
inspect_gene <- "Arhgap26"

# 1. Both mark tests used the same coordinates. Bring the assay means
# and signed effects back together on the full locus key. Signs refer to
# mutant minus control. Each q comes from its own family of tests.
mc <- tested %>% transmute(chrom=paste0("chr",Chromosome),start=Start,end=End,gene=name,
                           mc_ctrl,mc_mut,mc_diff=mc_delta,mc_q)
hmc <- tested %>% transmute(chrom=paste0("chr",Chromosome),start=Start,end=End,gene=name,
                            hmc_ctrl,hmc_mut,hmc_diff=hmc_delta,hmc_q)
unpaired <- bind_rows(anti_join(mc,hmc,by=key),anti_join(hmc,mc,by=key))
if (nrow(unpaired)) {
  print(head(unpaired))
  stop("A DNA comparison is missing one component")
}
paired <- inner_join(mc,hmc,by=key,relationship="one-to-one")
stopifnot(all(abs(paired$mc_mut-paired$mc_ctrl-paired$mc_diff)<1e-10),
          all(abs(paired$hmc_mut-paired$hmc_ctrl-paired$hmc_diff)<1e-10))
paired <- paired %>%
  mutate(cg_coordination=mc_q<alpha & hmc_q<alpha & mc_diff>0 & hmc_diff<0,
         cg_reverse=mc_q<alpha & hmc_q<alpha & mc_diff<0 & hmc_diff>0,
         symbol_is_unique=!duplicated(gene) & !duplicated(gene,fromLast=TRUE))
print(paired %>% filter(gene==inspect_gene))
print(with(paired,table(symbol_is_unique,cg_coordination)))
write_precise(paired,file.path(panel_dir,"cg_coordination_interval_calls.tsv.gz"))

# 2. A downstream assay keyed by symbol alone cannot tell us which
# interval it refers to. Retain only unique names for that comparison.
dna <- filter(paired,symbol_is_unique)
ambiguous <- filter(paired,!symbol_is_unique)
stopifnot(!anyDuplicated(dna$gene))
write_precise(dna,file.path(panel_dir,"cg_coordination_unique_symbols.tsv.gz"))
write_precise(ambiguous,file.path(panel_dir,"cg_multilocus_symbols.tsv"))

# 3. The historical quadrant panel instead selected the smallest q in
# each mark independently. Expose both positions and the affected symbols.
old_mc <- minimum_q$adult_mc %>% transmute(gene,mc_chr=chr,mc_start=start,mc_end=end,
                                          mc_q=dmr_qvalue,mc_diff=mod_difference)
old_hmc <- minimum_q$adult_hmc %>% transmute(gene,hmc_chr=chr,hmc_start=start,hmc_end=end,
                                           hmc_q=dmr_qvalue,hmc_diff=mod_difference)
representatives <- inner_join(old_mc,old_hmc,by="gene",relationship="one-to-one") %>%
  mutate(same_interval=mc_chr==hmc_chr & mc_start==hmc_start & mc_end==hmc_end,
         called_both=mc_q<alpha & hmc_q<alpha,coordinated=called_both & mc_diff>0 & hmc_diff<0)
stopifnot(nrow(representatives)==n_distinct(paired$gene))
changes <- representatives %>% filter(gene %in% ambiguous$gene)
print(changes %>% select(gene,same_interval,called_both,coordinated))
cat(sum(!changes$same_interval),"cross-locus pairs among",nrow(changes),"ambiguous names\n")
write_precise(changes,file.path(panel_dir,"representative_changes.tsv"))
cat("Saved",nrow(paired),"interval calls and",nrow(dna),"unique gene symbols in",panel_dir,"\n")
