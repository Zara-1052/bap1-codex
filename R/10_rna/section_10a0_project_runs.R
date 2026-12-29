# 10_rna/section_10a0_project_runs.R
# Which runs in the deposited project supply the nuclear RNA comparison?
# Unit    One ENA run accession, before reordering by route or age.
# Inputs  All-project ENA manifest and retained RNA-specific ENA fields.
# Outputs 10_rna/tables/{project_runs,public_rnaseq_selected,archive_queries}.tsv.
# From research/R in cleave run   Rscript 10_rna/section_10a0_project_runs.R

suppressPackageStartupMessages(library(dplyr))
deposits <- "../investigations/rna/tables"
out <- "10_rna/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
project <- "PRJNA1418631"
strategy <- "RNA-Seq"
fields <- c("run_accession","sample_accession","experiment_title","library_strategy","fastq_bytes")
details <- c("fastq_ftp","read_count","base_count","fastq_md5")

# 1. The first ENA report covers every assay. The original
# command filtered a second report on its fourth field. Only the
# RNA subset of that second report survives. Reconstruct membership
# independently in the first, which stores the same field by name.
read_manifest <- function(name) {
  read.delim(file.path(deposits,name),quote="",colClasses="character",na.strings=NULL)
}
runs <- read_manifest("public_bioproject_ena.tsv")
lookup <- read_manifest("public_rnaseq_fastq.tsv")
stopifnot(all(runs$study_accession==project),!anyDuplicated(runs$run_accession),
          names(lookup)[4]=="library_strategy",!anyDuplicated(lookup$run_accession))
runs$selected <- runs$library_strategy==strategy
print(with(runs,table(library_strategy,library_source,selected)))
selected <- runs[runs$selected,fields]
excluded <- runs[!runs$selected,]
print(head(excluded[c("run_accession","library_strategy","experiment_title")]))
write.table(runs,file.path(out,"project_runs.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

# 2. Deduplication would hide conflicting sample titles or sizes.
# Match on all shared fields before attaching mate and count metadata.
# Recover the order of the second query independently of the first.
unavailable <- anti_join(selected,lookup,by=fields)
unexpected <- anti_join(lookup,selected,by=fields)
if (nrow(unavailable)+nrow(unexpected)>0L) {
  print(list(unavailable=unavailable,unexpected=unexpected))
  stop("Check the ENA reports before changing the sample set")
}
order_key <- lookup %>% mutate(request=row_number()) %>%
   dplyr::select(run_accession,request,all_of(details))
joined <- selected %>% mutate(project_order=row_number()) %>%
   inner_join(order_key,by="run_accession",relationship="one-to-one") %>% arrange(request)
print(head(joined[c("request","project_order","run_accession","sample_accession")]))
write.table(joined[names(lookup)],file.path(out,"public_rnaseq_selected.tsv"),sep="\t",
            row.names=FALSE,quote=FALSE)

# 3. The BioSample request used the numeric part of each SAMN ID,
# while the SRA request used the full SRR ID. Keep these keys aligned
# with the retained XML order even though the model order differs.
stopifnot(all(grepl("^SAMN[0-9]+$",joined$sample_accession)),all(grepl("^SRR[0-9]+$",joined$run_accession)))
query <- joined %>% transmute(request,project_order,run_accession,sample_accession,
                 biosample_id=substring(sample_accession,5L),sra_id=run_accession)
cat("BioSample IDs",paste(query$biosample_id,collapse=","),"\n")
cat("SRA runs",paste(query$sra_id,collapse=","),"\n")
write.table(query,file.path(out,"archive_queries.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
cat("Saved",nrow(joined),"RNA runs and",nrow(excluded),"exclusions in",out,"\n")
