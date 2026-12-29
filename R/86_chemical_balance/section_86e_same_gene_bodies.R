# 86_chemical_balance/section_86e_same_gene_bodies.R
# Does a change in CA methylation point to more 5mCG in the same gene?
# Unit: one eligible adult gene body with the full versioned gene ID.
# Inputs: 86a clean genes, 01 donor links, 45a offsets, 66a2 and 66c
#         deep EM-seq, 66l2 merged CAC sites and 10d RNA.
# Outputs: 86_chemical_balance/tables/{chemistry_link.rds,link_losses.tsv.gz,
#          linked_pools.tsv,example_CA.tsv}
# Working directory: research/R
# Rscript 86_chemical_balance/section_86e_same_gene_bodies.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/pool_changes.R")
source("shared/decimal_input.R")
folder <- "66_noncg/tables"
roster <- read.delim("45_acquisition/tables/libraries.tsv") %>% filter(stage=="adult")
donors <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
features <- c("CA_d_ols_lambda","CA_d_raw","CA_edger_logFC","CA_d_quantile",
              "CA_d_subtract_lambda","CY_d_raw")
locations <- c("chrom","start","end")
gene_key <- c(locations,"gene_id")
deep <- tsv_decimal(file.path(folder,"deep_gene.tsv.gz"),c("gene_id","chr","start","end","analysis",features)) %>%
        rename(chrom=chr)
measured <- data.table::fread(file.path(folder,"deep_counts.tsv.gz"),data.table=FALSE)
profiles <- as.data.frame(readRDS(file.path(folder,"combined_intervals.rds")))
rna <- tsv_decimal("10_rna/tables/salmon_adult_adjusted_genes.tsv",c("gene_id","log2FoldChange","baseMean","in_model"))
data.table::setDTthreads(1L)

# 1. EM and evoC list the same adult pools in different orders.
# Align them using all 24 donor rows first. A sample has three donors.
map <- donors %>% group_by(sample,em_sample) %>% summarise(donors=n(),.groups="drop")
pools <- roster %>% left_join(map,by=c("sample_id"="sample"),relationship="one-to-one")
stopifnot(all(pools$donors==3L),!anyDuplicated(pools$em_sample),all(pools$offset==8:15))
print(pools)
write_precise(pools,file.path(chemistry_tables,"linked_pools.tsv"))

# 2. Start with the per-pool fraction of protected CA reads, then
# subtract control from mutant within sex and batch. Unlike the
# combined CAC track below, each covered read contributes to the sum.
stopifnot(!anyDuplicated(measured[c("gene_id","sample_id")]),!anyDuplicated(deep$gene_id))
fractions <- lapply(pools$em_sample,function(sample) {
  a <- measured[measured$sample_id==sample, ]
  j <- match(deep$gene_id,a$gene_id)
  a$CA_meth_reads[j]/a$CA_total_coverage[j]*100
})
for (k in 1:4) deep[[paste0("ca",k-1L)]] <- fractions[[k+4L]]-fractions[[k]]
eligible <- deep %>% filter(analysis) %>% select(all_of(c(gene_key,paste0("ca",0:3),features)))
stopifnot(max(abs(pool_mean(eligible,"ca")-eligible$CA_d_raw))<1e-8)
one <- measured %>% filter(gene_id==eligible$gene_id[1]) %>%
  transmute(gene_id,em_sample=sample_id,CA_meth_reads,CA_total_coverage,
            protected_percent=100*CA_meth_reads/CA_total_coverage)
example <- left_join(pools,one,by="em_sample",relationship="one-to-one")
print(select(example,gene_id,em_sample,offset,CA_meth_reads,CA_total_coverage,protected_percent))
write_precise(example,file.path(chemistry_tables,"example_CA.tsv"))

# 3. Require both location and ID for each gene. The deep merged
# track has one row per full-width gene interval, and no gene ID in
# this projection. Count common CAC positions before taking its mean.
genes <- read_chemistry("genes") %>% filter(clean_v2,defined)
stopifnot(!anyDuplicated(genes$gene_id),!anyDuplicated(eligible$gene_id))
missing_CA <- anti_join(genes,eligible,by=gene_key)
unused_CA <- anti_join(eligible,genes,by=gene_key)
linked <- inner_join(genes,eligible,by=gene_key,relationship="one-to-one")
cac <- profiles %>% filter(feature=="gene") %>%
       transmute(chrom=chr,start,end,CAC=100*(CAC_mut-CAC_ctrl)/CAC_n,CAC_n)
stopifnot(!anyDuplicated(cac[locations]))
missing_CAC <- anti_join(linked,cac,by=locations)
matched <- inner_join(linked,cac,by=locations,relationship="one-to-one")

# 4. RNA need not be testable for every DNA location. Keep the
# missing RNA explicitly. It excludes the gene only for that predictor.
rna_fit <- filter(rna,in_model) %>% select(gene_id,log2FoldChange,baseMean)
missing_RNA <- anti_join(matched,rna_fit,by="gene_id")
final <- left_join(matched,rna_fit,by="gene_id",relationship="one-to-one")
lost <- bind_rows(no_CA=missing_CA[gene_key],no_CG=unused_CA[gene_key],
                  no_CAC=missing_CAC[gene_key],no_RNA=missing_RNA[gene_key],.id="reason")
print(count(lost,reason))
print(head(lost))
stopifnot(!anyDuplicated(final$gene_id))
saveRDS(final,file.path(chemistry_tables,"chemistry_link.rds"))
write_precise(lost,file.path(chemistry_tables,"link_losses.tsv.gz"))
cat(nrow(final),"genes with CA and CG,",sum(!is.na(final$log2FoldChange)),"with RNA in",chemistry_tables,"\n")
