# Rscript verification/rna/check_10a0.R from research/R in cleave
# All run IDs, common ENA fields, request order and merged metadata
# are discrete. Check the unchanged downstream bytes independently.
source("verification/core/compare.R")
root <- "10_rna/tables"
old <- "../investigations/rna/tables"
previous <- "verification/rna/iterations/embedded/10a_before_selector"
manifest <- read.delim(file.path(root,"project_runs.tsv"))
x <- read.delim(file.path(root,"public_rnaseq_selected.tsv"),colClasses="character")
queries <- read.delim(file.path(root,"archive_queries.tsv"),colClasses="character")
bio <- xml2::read_xml(file.path(old,"public_rnaseq_biosamples.xml"),options="NONET")
rna <- xml2::read_xml(file.path(old,"public_rnaseq_runs.xml"),options="NONET")
samples <- xml2::xml_find_all(bio,"./BioSample")
ids <- xml2::xml_find_all(rna,".//RUN")
stopifnot(nrow(manifest)==105L,sum(manifest$selected)==24L,all(manifest$selected==(manifest$library_source=="TRANSCRIPTOMIC")))
reference <- read.delim(file.path(old,"public_rnaseq_fastq.tsv"),colClasses="character")
a <- data.frame(biosample_id=xml2::xml_attr(samples,"id"),sample_accession=xml2::xml_attr(samples,"accession"),
    sra_id=xml2::xml_attr(ids,"accession"))
stopifnot(identical(queries$request,as.character(seq_len(nrow(queries)))),all(queries$sra_id==queries$run_accession))
# The ENA read_count and base_count can refer to archive export or
# original run metadata. Inspect each value relative to the SRA record.
rna_counts <- data.frame(run_accession=xml2::xml_attr(ids,"accession"),
     read_count=xml2::xml_attr(ids,"total_spots"),base_count=xml2::xml_attr(ids,"total_bases"))
tests <- list(membership=compare_tables(x,reference,"all selected ENA fields"),
 attr=compare_tables(queries[names(a)],a,"returned XML order"),
 counts=compare_tables(x[names(rna_counts)],rna_counts,"RNA depth keys"))
unchanged <- c("gencode_vM10_genes_bed_coordinates","gencode_vM10_transcript_gene",
         "public_original_fastqs","public_rnaseq_samples","public_rnaseq_biology")
hash <- function(folder) data.frame(file=unchanged,
    digest=vapply(file.path(folder,paste0(unchanged,".tsv")),function(f) digest::digest(file=f,algo="sha256"),""))
tests$bytes <- compare_tables(hash(root),hash(previous),"five 10a outputs","file")
print(hash(root))
save_comparison(do.call(rbind,tests),"verification/rna/10a0.tsv")
