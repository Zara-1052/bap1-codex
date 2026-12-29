# 18_local_rna/section_18c_local_annotation.R
# Which summits lie near genes, exons or known splice junctions?
# Unit    One 1 kb core, with 4 kb gene context and a 10 kb annotation search
# Inputs  18b sites, GENCODE vM10 and vM25 GTFs on EC2
# Outputs 18_local_rna/tables/{context,local_annotation,known_junctions}_* and annotation_inputs.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18c_local_annotation.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("18_local_rna/local_annotation.R")
out <- "18_local_rna/tables"
sites <- read.delim(file.path(out,"sites.tsv"))
input <- data.frame(version = names(gtf_paths),path = unname(gtf_paths),bytes = file.size(gtf_paths))
input$sha256 <- vapply(input$path,function(path) digest::digest(file = path,algo = "sha256"),character(1))
readr::write_tsv(input,file.path(out,"annotation_inputs.tsv"),num_threads = 1)

# 18c.1  Check the exon parser
# Both releases contain unquoted exon numbers. Keep the earlier quoted-only
# field beside each exon so the historical loss of first exons is inspectable.
for (version in names(gtf_paths)) {
  models <- local_models(gtf_paths[[version]],sites)
  features <- models$annotation %>% distinct() %>% arrange(chrom,start,end,kind)
  exons <- features %>% filter(kind == "exon")
  print(table(first = exons$exon_number == 1,quoted = !is.na(exons$quoted_number)))
  annotation <- features %>% dplyr::select(-quoted_number)
  readr::write_tsv(annotation,file.path(out,paste0("local_annotation_",version,".tsv.gz")),
                   na = "",num_threads = 1)
  readr::write_tsv(exons,file.path(out,paste0("exon_parser_",version,".tsv.gz")),num_threads = 1)

  # 18c.2  Preserve joins across distant exons
  # A junction with one endpoint in the window may have a distant partner.
  junctions <- model_junctions(models$exons,sites)
  readr::write_tsv(junctions,file.path(out,paste0("known_junctions_",version,".tsv.gz")),num_threads = 1)

  # 18c.3  Describe both local strands before assigning intronic orientation
  context <- summit_context(sites,annotation)
  print(context[context$site_id %in% c("r30","r361","r744"), ])
  print(table(context$core_context,context$intronic_no_exon))
  readr::write_tsv(context,file.path(out,paste0("context_",version,".tsv")),num_threads = 1)
  cat(version,nrow(annotation),"nearby models and",nrow(junctions),"junctions saved to",out,"\n")
}
