# 86_chemical_balance/section_86a_individual_amounts.R
# Does higher 5mCG reflect more modified cytosines or a different chemical mixture?
# Unit: a full adult gene body or H2AK119ub peak in a matched pair of pools.
# Inputs: 07c restored counts, 09a calls, 45a library order, 80b exclusion mask,
#         03 all coding spans. Outputs: 86_chemical_balance/tables/{genes,
#         peaks}_chemistry.rds, example_pools.tsv and eligibility.tsv.gz
# Working directory: research/R
# Rscript 86_chemical_balance/section_86a_individual_amounts.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/pool_changes.R")
dir.create(chemistry_tables,recursive=TRUE,showWarnings=FALSE)
count_dir <- "07_regional_counts/tables"
effect_dir <- "09_endpoint_effects/tables"
samples <- read.delim("45_acquisition/tables/libraries.tsv") %>% filter(stage=="adult")
annotation <- read.delim("03_regions/tables/genes.tsv.gz") %>% filter(gene_type=="protein_coding")
mask <- region_exclusions()
data.table::setDTthreads(1L)
stopifnot(identical(samples$offset,8:15),all(samples$batch==rep(1:2,4)),
      all(samples$sex==rep(c("female","female","male","male"),2)),
      all(samples$condition==rep(c("control","mutant"),each=4)),!anyDuplicated(annotation$gene_id))

# 1. Inspect one gene in all eight samples. A cytosine called modified
# without a subtype belongs to T but not to S. Only S enters the share.
genes <- readRDS(file.path(count_dir,"adult_genes.rds"))
one <- genes[which(genes$eligible)[1], ]
p <- chemical_percentages(one,samples)
parts <- split_methylation(p)
example <- data.frame(row_id=one$row_id,gene=one$gene_id,pool=samples$sample_id,
       depth=drop(p$depth),M=drop(p$M),H=drop(p$H),T=drop(p$T),S=drop(parts$S),
       untyped=drop(p$T-parts$S),H_share=drop(parts$share),row.names=NULL)
print(example)
print(data.frame(pair=pool_labels,amount=drop(parts$delta$amount),composition=drop(parts$delta$composition),
                 M=drop(parts$delta$M)))
write_precise(example,file.path(chemistry_tables,"example_pools.tsv"))

# 2. Corrected starts are zero-based and ends are exclusive. A gene
# can overlap another coding gene that failed the DNA coverage rule.
# Therefore compare against the complete coding annotation here.
measure_intervals <- function(rows,unit) {
  z <- rows[rows$eligible, ]
  stopifnot(!anyDuplicated(z$row_id))
  effects <- read.delim(file.path(effect_dir,paste0("adult_",unit,"_effects.tsv.gz")))
  p <- chemical_percentages(z,samples)
  parts <- split_methylation(p)
  d <- transmute(z,row_id,chrom,start=zero_based_start,end=exclusive_end,
                 width=exclusive_end-zero_based_start,Annotation)
  d <- attach_calls(d,effects,parts)
  d$oppose <- d$call_M==1 & d$call_H== -1
  d$clean_v2 <- !overlaps_bed(d,mask)
  d$defined <- parts$defined
  d$strong <- rowSums(parts$S>=20)==8L & rowSums(p$depth>=100)==8L
  d$corrected_sites <- z$corrected_sites
  if (unit=="genes") {
    j <- match(z$gene_id,annotation$gene_id)
    stopifnot(!anyNA(j),all(d[c("chrom","start","end")]==annotation[j,c("chrom","start","end")]))
    d$gene_id <- z$gene_id
    d$name <- z$name
    d$isolated <- !annotation$overlapping_gene[j]
  }

  # 3. The 20-point filter uses the sum of component fractions.
  # Also test the exact count inequality to locate any rounding tie.
  exact <- rowSums(5*p$modified>=p$depth)==8L & rowSums(p$depth>=100)==8L
  check <- data.frame(unit,d[c("row_id","chrom","start","end","clean_v2","oppose","defined","strong")],
                      strong_counts=exact,min_depth=apply(p$depth,1,min),min_fraction=apply(parts$S,1,min))
  print(with(check,table(defined,clean_v2)))
  print(head(check[!check$defined, ]))
  print(head(check[check$strong!=check$strong_counts, ],3))
  for (field in names(parts$delta)) d[paste0(field,0:3)] <- as.data.frame(parts$delta[[field]])
  list(data=as.data.frame(d),support=check)
}
gene <- measure_intervals(genes,"genes")
peaks <- readRDS(file.path(count_dir,"adult_peaks.rds"))
peak <- measure_intervals(peaks,"peaks")
eligibility <- bind_rows(gene$support,peak$support)
saveRDS(gene$data,file.path(chemistry_tables,"genes_chemistry.rds"))
saveRDS(peak$data,file.path(chemistry_tables,"peaks_chemistry.rds"))
write_precise(eligibility,file.path(chemistry_tables,"eligibility.tsv.gz"))
cat(nrow(gene$data),"genes,",nrow(peak$data),"peaks and",
    sum(eligibility$strong!=eligibility$strong_counts),"strong threshold ties in",chemistry_tables,"\n")
