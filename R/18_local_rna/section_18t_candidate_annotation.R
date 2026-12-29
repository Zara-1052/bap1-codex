# 18_local_rna/section_18t_candidate_annotation.R
# Which entire transcripts could explain splicing near a selected window?
# Unit    One gene body touching ±5 kb of a candidate, including all its exons
# Inputs  18s candidates, 45f M25 genes, 10a M10 genes, both GTFs on EC2
# Outputs 18_local_rna/tables/tile_case_annotation_* and tile_case_known_* for both versions
# From research/R in cleave run   Rscript 18_local_rna/section_18t_candidate_annotation.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("18_local_rna/local_annotation.R")
out <- "18_local_rna/tables"
cases <- read.delim(file.path(out,"tile_cases.tsv.gz"))
reference <- list(M25 = as.data.frame(readRDS("45_acquisition/tables/gene.rds")),
                  M10 = read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv"))
regions <- GRanges(cases$chrom,IRanges(cases$center-5000L+1L,cases$center+5000L))

# 18t.1  Collect all neighboring genes before looking for splice junctions
# Only one end of a splice needs to be local, so keep the complete gene.
for (version in names(reference)) {
  genes <- reference[[version]]
  bodies <- GRanges(genes$chrom,IRanges(genes$start+1L,genes$end))
  ids <- unique(genes$gene_id[overlapsAny(bodies,regions)])
  models <- local_models(gtf_paths[[version]],cases,genes = ids)
  annotation <- models$annotation %>%
    dplyr::select(chrom,start,end,strand,kind,gene_id,gene_name,transcript_id,exon_number)
  stopifnot(setequal(ids,annotation$gene_id[annotation$kind == "gene"]))
  junctions <- model_junctions(models$exons)
  readr::write_tsv(annotation,file.path(out,paste0("tile_case_annotation_",version,".tsv.gz")),num_threads = 1)
  readr::write_tsv(junctions,file.path(out,paste0("tile_case_known_",version,".tsv.gz")),num_threads = 1)
  cat(version,length(ids),"complete genes,",nrow(annotation),"models and",nrow(junctions),
      "known junctions saved to",out,"\n")
}
