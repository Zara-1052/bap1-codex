# 97_chromatin_discussion/section_97c10_derepression.R
# What does the RNA measurement support at Iqsec3 and the Hox clusters?
# Unit    A GENCODE vM10 gene and an age-specific RNA model. The Hox histone unit is a pair of libraries.
# Inputs  10a and 10d including both quantifications, Hox and RING1B measurements from 25g, 25j and 25l.
# Outputs 97_chromatin_discussion/tables/{rna_scope,locus_rna,hox_share,hox_pairs,ring_support,ring_pairs}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c10_derepression.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

samples <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
original <- "10_rna/tables"
recounted <- "10_rna/requantified/models"
models <- c(p12="salmon_p12_all_import_adjusted",adult="salmon_adult_adjusted")
focal <- "Iqsec3"
hox_pattern <- "^Hox[a-d][0-9]+$"
minimum <- 10L
threshold <- 0.05

# 1. The RNA analysis called 'P12' includes P11 mice. The early
# Iqsec3 result is the fit using transcript lengths imported with
# all adult and early samples. 10d also offers an early-only import.
scope <- samples %>% count(stage,age_days,condition)
print(scope)
write_precise(scope,file.path(out,"rna_scope.tsv"))

# Use the age-specific model family unchanged. Require at least ten
# estimated fragments in total after per-library rounding. An absent
# p-value and a nonsignificant p-value have different interpretations.
measure_genes <- function(folder,stage_id,quantification) {
  m <- models[[stage_id]]
  genes <- read.delim(file.path(folder,paste0(m,"_genes.tsv")))
  design <- read.delim(file.path(folder,paste0(m,"_design.tsv")),check.names=FALSE)
  counts <- read.delim(file.path(folder,"salmon_all_estimated_gene_fragments.tsv"))
  cohort <- filter(samples,stage==stage_id)
  stopifnot(identical(design$accession,cohort$accession),
      all(design$conditionmut==(cohort$condition=="mut")),!anyDuplicated(counts$gene_id))
  focus <- genes %>% filter(gene_symbol==focal |
       (stage_id=="adult" & grepl(hox_pattern,gene_symbol)))
  fragments <- counts %>% filter(gene_id %in% focus$gene_id)
  total <- data.frame(gene_id=fragments$gene_id,
    fragments=rowSums(round(fragments[,design$accession])))
  x <- focus %>% left_join(total,by="gene_id",relationship="one-to-one") %>%
    mutate(stage=stage_id,model=m,branch=quantification,
       eligible=gene_in_transcript_index & !is.na(fragments) & fragments>=minimum,
       fold=2^log2FoldChange,
       result=case_when(!eligible ~ "outside model",is.na(padj) ~ "no adjusted p",
          padj>=threshold ~ "no call",log2FoldChange>0 ~ "higher",TRUE ~ "lower"))
  if (any(x$eligible!=x$in_model)) {
    print(filter(x,eligible!=in_model))
    stop("Check RNA eligibility")
  }
  stopifnot(!anyDuplicated(x$gene_symbol),sum(x$gene_symbol==focal)==1)
  x
}
early <- measure_genes(original,"p12","retained")
adult <- measure_genes(original,"adult","retained")
print(early[,c("gene_id","log2FoldChange","fold","padj")])
print(filter(adult,in_model) %>% select(gene_symbol,fragments,baseMean,log2FoldChange,fold,padj))

# Only adult reads remain for a second quantification. Re-estimating
# those counts can change even the early all-library import.
genes <- bind_rows(early,adult,measure_genes(recounted,"p12","adult_requantified"),
                   measure_genes(recounted,"adult","adult_requantified"))
print(count(filter(genes,gene_symbol!=focal),branch,result))
write_precise(genes,file.path(out,"locus_rna.tsv"))

# 2. The Hox estimate compares counts over four cluster spans as a
# share of each library. Give each of six matched library comparisons
# equal weight. An equal-weight mean over dates gives another value.
# 25g uses exact endpoints for fragment membership. The 25j
# alternative assigns that membership using 50 bp bins.
reported <- read.delim("25_assays/tables/excess/hox_pair_effects.tsv") %>%
  filter(assay=="H2AK119ub_adult_reference") %>%
  transmute(version="reported",pair,date=sub("_.*","",pair),e_ctrl,e_mut,
            log2_ratio=log2(e_mut/e_ctrl))
alternative <- read.delim("25_assays/tables/hox/hox_pairs.tsv") %>%
  filter(assay=="adult_ub",region=="hoxspan",release=="current") %>%
  transmute(version="span",pair,date,e_ctrl=hox_enrich_ctrl,e_mut=hox_enrich_mut,
            log2_ratio=log2(e_mut/e_ctrl))
hox <- bind_rows(reported,alternative)
stopifnot(!anyDuplicated(hox[c("pair","version")]),setequal(reported$pair,alternative$pair))
shares <- hox %>% group_by(version) %>% summarise(n_pairs=n(),n_dates=n_distinct(date),
    per_pair=mean(log2_ratio),negative=sum(log2_ratio<0),
    per_date=mean(tapply(log2_ratio,date,mean)),.groups="drop")
print(shares)
write_precise(hox,file.path(out,"hox_pairs.tsv"))
write_precise(shares,file.path(out,"hox_share.tsv"))

# 3. Keep the three RING1B comparisons on 260810 separate from
# 260430. The model in 25l relates the excess signal at gains to
# the excess signal in quiet chromatin. A gain under that model
# says little about the absolute amount available elsewhere.
ring <- read.delim("25_assays/tables/ring/ring1b_by_pair.tsv",colClasses=c(date="character")) %>%
  mutate(designated=date=="260810")
stopifnot(!anyDuplicated(ring[c("version","pair")]))
supported <- ring %>% group_by(version,designated,date) %>%
  summarise(pairs=n(),positive_raw=sum(raw_ub_up>0),positive_adjusted=sum(adj_ub_up>0),
     ub_gain_raw=mean(raw_ub_up),ub_gain_adjusted=mean(adj_ub_up),
     hox_raw=mean(raw_hox),hox_adjusted=mean(adj_hox),.groups="drop")
print(supported)
write_precise(ring,file.path(out,"ring_pairs.tsv"))
write_precise(supported,file.path(out,"ring_support.tsv"))
cat("Saved expression and separate Hox and RING1B results in",out,"\n")
