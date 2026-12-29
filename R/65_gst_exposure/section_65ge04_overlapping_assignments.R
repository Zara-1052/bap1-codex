# 65_gst_exposure/section_65ge04_overlapping_assignments.R
# How often does an assigned GST gain physically overlap the measured gene?
# Unit    A named GST peak and its own DNA interval, then one aligned gene.
# Inputs  65ge03 joint records, 66q1 peak table, original masks and 08e fits.
# Outputs 65_gst_exposure/tables/{all_symbols.rds,peak_members.tsv.gz,
#         eligibility_exceptions.tsv,counted_genes.tsv.gz,eligibility_analyzed.tsv.gz}.
# From research/R in mariner_env run
# Rscript 65_gst_exposure/section_65ge04_overlapping_assignments.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_exposure/local_inputs.R")
d <- read_local("joint_symbols.rds")
peaks <- gst_input()
masks <- chromosome_masks()
amount <- read_gst("genes_sex_batch_equivalence.tsv.gz","08_pool_models/tables")
models <- read_gst("genes_sex_batch_models.tsv.gz","08_pool_models/historical")

# 1. Within a symbol, keep a peak only if its closed interval intersects
# the gene BED [start,end). Carry every excluded peak and the reason.
candidate <- peaks %>% filter(SYMBOL %in% d$gene) %>%
   transmute(SYMBOL,seqnames,start,end,width,input_row,gain=FDR<threshold & Fold>0)
i <- match(candidate$SYMBOL,d$gene)
stopifnot(!anyNA(i),identical(candidate$SYMBOL,d$gene[i]))
q <- candidate %>% transmute(chrom=seqnames,start=start-1L,end)
candidate <- candidate %>% mutate(
    local=seqnames==d$chrom[i] & start<=d$end[i] & end>d$start[i],
    autosomal=seqnames %in% autosomes,cre=overlaps_bed(q,masks$cre),
    artifact=overlaps_bed(q,masks$artifact),clean=autosomal & !cre & !artifact)
print(with(candidate,table(local,clean,gain)))
write_precise(candidate,file.path(local_tables,"peak_members.tsv.gz"))

# 2. Sum appearances separately for assigned, locally overlapping
# and mask-passing peaks. A gene with both directions still has a gain.
per_gene <- function(use) tabulate(i[use],nrow(d))
d$n_local_clean <- per_gene(candidate$local & candidate$clean)
d$any_local_clean <- d$n_local_clean>0
d$GST_local_clean_gain <- per_gene(candidate$local & candidate$clean & candidate$gain)>0
d$any_assigned_clean <- per_gene(candidate$clean)>0
d$GST_assigned_clean_gain <- per_gene(candidate$clean & candidate$gain)>0
d$any_local <- per_gene(candidate$local)>0
d$GST_local_gain <- per_gene(candidate$local & candidate$gain)>0
stopifnot(all(per_gene(rep(TRUE,length(i)))==d$n),all(d$GST_any_gain==(per_gene(candidate$gain)>0)))
saveRDS(d,file.path(local_tables,"all_symbols.rds"))
exceptions <- filter(d,!aligned | gain_ambiguous)
print(head(exceptions %>% select(gene,chrom,GST_peak_chr,aligned,gain_ambiguous)))
write_precise(exceptions,file.path(local_tables,"eligibility_exceptions.tsv"))

# 3. Restore the sex- and batch-adjusted count calls without using
# the archival DNA q values. Compute BH over all fitted autosomal
# records separately in each mark. Join to the joint genes only after.
fit_call <- function(label,direction) {
  x <- models %>% filter(method=="edgeR",mark==label)
  index <- match(amount$source_idx,x$source_idx)
  stopifnot(!anyNA(index),!anyDuplicated(index))
  q <- p.adjust(x$p[index],method="BH")
  stopifnot(max(abs(q-x$q[index]))<1e-12)
  q<threshold & x$beta[index]*direction>0
}
mc <- fit_call("mc",1)
hm <- fit_call("hmc",-1)
stopifnot(all((mc & hm)==amount$edge_opposed))
assay <- amount %>% transmute(gene=name,chrom,start,end,edge_opposed=mc & hm,analysis,
                              mc_delta,hmc_delta,modc_delta,new_sites)
joined <- left_join(d,assay,by=region_key,relationship="one-to-one") %>%
  mutate(reason=case_when(is.na(analysis) ~ "outside autosomal test",
             !analysis ~ "genomic mask",!aligned ~ "disjoint annotation",TRUE ~ "included"))
print(table(joined$reason))
write_precise(joined,file.path(local_tables,"counted_genes.tsv.gz"))
eligible <- filter(joined,reason=="included")
print(with(eligible,table(any_local_clean,GST_local_clean_gain,edge_opposed)))
write_precise(eligible,file.path(local_tables,"eligibility_analyzed.tsv.gz"))
cat("Saved",nrow(eligible),"clean aligned genes and",sum(eligible$n_local_clean),
    "local assignments in",local_tables,"\n")
