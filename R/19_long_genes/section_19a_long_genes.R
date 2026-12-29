# 19_long_genes/section_19a_long_genes.R
# Which M10 genes can link long-transcript contact panels and Bap1 RNA?
# Unit    One versioned M10 gene, separately one published contact transcript
# Inputs  10a/d annotations and RNA models, 14a–c lists, 15c normal markers,
#         03a PC1 bins, blacklists and four nuclear locus definitions
# Outputs 19_long_genes/tables/{genes,gene_identity,pc1}.tsv.gz
# From research/R in mariner_env run   Rscript 19_long_genes/section_19a_long_genes.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("19_long_genes/regions.R")
rna <- "10_rna/tables"
panels <- "14_perturbations/tables"
reference <- "15_cell_identity/tables"
nuclear <- Sys.getenv("RNA_NUCLEAR_TABLES","37_nuclear/tables")
out <- "19_long_genes/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
minimum_span <- 100000L

# 19a.1  Keep long genes and the original published contact genes
# This historical choice preserves the original panel names even if the
# current locus verification disagrees. 19e separately excludes disputed
# parents from the primary comparison. A member shorter than 100 kb stays
# visible until that filter.
genes <- read_long(file.path(rna,"gencode_vM10_genes_bed_coordinates.tsv")) %>%
  rename(gid = gene_id_unversioned,name = gene_symbol) %>% mutate(length = end-start)
selected <- read_long(file.path(panels,"published_gene_sets.tsv")) %>% filter(panel_type == "contact_long_gene")
stopifnot(!anyDuplicated(genes$gid),all(selected$gid %in% genes$gid),
          setequal(unique(selected$panel),contact_panels))
eligible <- filter(genes,chrom %in% autosomes,length >= minimum_span | gid %in% selected$gid)
missing <- anti_join(selected,eligible,by = "gid")
print(select(missing,gid,panel,all_symbols))
long <- bind_cols(eligible,mask_flags(eligible))
for (label in contact_panels) long[[label]] <- long$gid %in% selected$gid[selected$panel == label]
stopifnot(!any(long$etv1_loss & long$etv1_gain))
long <- long %>% mutate(
  panel = case_when(brd4_loss & etv1_loss ~ "both_down",brd4_loss & etv1_gain ~ "opposite",
                    brd4_loss ~ "Brd",etv1_loss ~ "Etv",etv1_gain ~ "Etv_up",TRUE ~ "other"),
  center = floor((start+end)/2),tss = ifelse(strand == "+",start,end-1L),
  mb5 = paste0(chrom,"_",floor(center/5000000)))
print(table(long$panel,long$biotype))
print(filter(long,length < minimum_span) %>% select(name,gid,panel,length))

# 19a.2  Reconcile every published transcript with its assigned gene span
# The denominator for a partial overlap is the published transcript width.
# Multiple transcripts can refer to one gene. Keep both complete and
# inconsistent assignments and all source rows before any gene-level test.
tx <- read_long(file.path(panels,"long_transcripts.tsv.gz")) %>%
  rename(panel = group,source_name = name)
assignment <- read_long(file.path(panels,"published_transcript_mapping.tsv.gz")) %>%
  filter(panel_type == "contact_long_gene") %>% select(panel,source_row,tx,gid,same_symbol)
mapped <- inner_join(tx,assignment,by = c("panel","source_row","tx"),relationship = "one-to-one")
identity <- mapped %>% inner_join(select(long,gid,chrom,start,end,name,length),by = "gid",
                              suffix = c("","_gene"),relationship = "many-to-one") %>%
  mutate(common = ifelse(chrom == chrom_gene,pmax(0,pmin(end,end_gene)-pmax(start,start_gene)),0),
         fraction = common/width) %>%
  select(panel,gid,name,tx,source_name,same_symbol,chrom,start,end,chrom_gene,start_gene,end_gene,
         width,length,common,fraction)
stopifnot(nrow(identity) == nrow(assignment),nrow(mapped) == nrow(tx))
print(filter(identity,fraction < .9))
write_long(identity,file.path(out,"gene_identity.tsv.gz"))

# 19a.3  Annotate the shared genes without using a Bap1 direction
# Overlaps answer whether a gene touches a locus, regardless of strand or
# fractional width. A gene can overlap several distinct locus definitions.
for (tag in c("enh","gene","lab","hgd")) {
  loci <- read_long(file.path(nuclear,paste0(tag,"_loci.tsv.gz")))
  long[[paste0(tag,"_touch")]] <- overlaps_bed(long,filter(loci,chrom %in% autosomes))
}
normal <- read_long(file.path(reference,"sepp_gene_reference.tsv.gz"))
state <- c("P7_diff2_vs_GCP_logFC","P14_defined_vs_diff2_logFC","adult_vs_P14_defined_logFC",
   unlist(lapply(c("adult","P14","P7"),function(age) paste0(age,"_GC_defined_",c("specificity","mean_gc_cpm")))))
long <- left_join(long,select(normal,gid,all_of(state)),by = "gid",relationship = "one-to-one")
effects <- read_long(file.path(panels,"bap1_effects.tsv.gz"))
for (age in c("adult","p12")) {
  # The original adult effect used genomic RNA. Keep this first estimate
  # beside the Salmon measurement of the same animals.
  earlier <- effects %>% filter(stage == age) %>% select(gid,chrom,start,end,baseline,bap1,se,q) %>%
      rename_with(~paste0(age,"_first_",.x),c(baseline,bap1,se,q))
  keys <- c("gid","chrom","start","end")
  unmatched <- anti_join(long,earlier,by = keys)
  if (nrow(unmatched)) {print(head(unmatched[keys]));stop("Unmatched Bap1 coordinates")}
  long <- left_join(long,earlier,by = keys,relationship = "one-to-one")
  sal <- read_long(file.path(rna,paste0("salmon_",age,"_adjusted_genes.tsv")))
  sal <- sal[match(long$gene_id,sal$gene_id), ]
  stopifnot(all(sal$chrom == long$chrom & sal$start == long$start & sal$end == long$end))
  long[paste0(age,"_",c("mean","RNA","se","q"))] <- sal[c("baseMean","log2FoldChange","lfcSE","padj")]
}
joint <- read_long(file.path(rna,"salmon_joint_adjusted_genotype_age_interaction.tsv"))
long[c("interaction_RNA","interaction_se","interaction_q")] <-
  joint[match(long$gene_id,joint$gene_id),c("log2FoldChange","lfcSE","padj")]
print(long %>% group_by(panel) %>% summarise(n = n(),early = sum(is.finite(p12_RNA)),adult = sum(is.finite(adult_RNA)),
  normal = sum(is.finite(adult_GC_defined_mean_gc_cpm)),cre = sum(cre),artifact = sum(artifact),.groups = "drop"))
write_long(long,file.path(out,"genes.tsv.gz"))

# 19a.4  Measure compartment PC1 in the same gene coordinates
# Weight by represented bp over bins with a finite score in all six maps.
# Fractions refer to the full M10 span even when some bins are missing.
pc <- select(long,gid)
for (age in c("P13","adult")) {
  bins <- read_long(file.path("03_regions/tables",paste0(age,"_pc1.tsv.gz"))) %>%
    filter(clean,if_all(all_of(replicates),is.finite))
  coverage <- overlap_widths(long,bins)
  weighted <- as.matrix(coverage$weights %*% as.matrix(bins[replicates]))
  scores <- divide_supported(weighted,coverage$width)
  pc[paste0(age,"_",replicates)] <- as.data.frame(scores)
  pc[[paste0(age,"_frac")]] <- coverage$width/long$length
  cat(age,sum(coverage$width >= long$length/2),"genes with at least half covered\n")
}
write_long(pc,file.path(out,"pc1.tsv.gz"),digits = 10L)
