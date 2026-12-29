# 23_peak_coordinates/section_23co12_rna_controls.R
# Can the added H2AK119ub bases alter a regional RNA model by moving a peak into a gene neighborhood?
# Unit    an adult gene and a slope from a chromosome-clustered model
# Inputs  26i covariates and regressions for the original refit, supplied results and requantification
# Outputs gene membership, changed peak counts and joined model terms with uncertainty
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co12_rna_controls.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "26_background"
original <- file.path(study,"tables")
revised <- file.path(out,study)
release <- c(refit="rna",supplied="rna/isolated",requantified="rna/requantified")
# 23co12.1  Keep each RNA response within its own release ----
# The gain panel is the same in each refit. A changed neighborhood
# can enter either through a 1 Mb midpoint count or within 5 kb of
# the gene. Keep both the earlier and half-open overlap tests from 26i.
old <- fread(file.path(original,"rna/gene_covariates.tsv.gz"))
new <- fread(file.path(revised,"rna/gene_covariates.tsv.gz"))
print(head(new[own_half_open>0,.(gene_id,gene_symbol,chrom,start,end,n_ubup,own_half_open)]))
id <- c("gene_id","chrom","start","end","mb")
inputs <- c("n_ubup","own_reported","own_half_open")
gene_differences <- model_differences <- membership <- list()
for (label in names(release)) {
  path <- release[[label]]
  a <- fread(file.path(original,path,"gene_covariates.tsv.gz"))
  b <- fread(file.path(revised,path,"gene_covariates.tsv.gz"))
  retained <- paired_rows(a,b,id)
  comparison <- measurement_changes(a,b,id,inputs)
  gene_differences[[label]] <- comparison[change!=0 | changed_missing]
  membership[[label]] <- comparison[,.(genes=.N,changes=sum(change!=0),newly_nonzero=sum(as_read==0 & workbook!=0),
                                lost_overlap=sum(as_read!=0 & workbook==0)),by=measure]

  # 23co12.2  Compare each retained model, including the no-local subset ----
  # The same gene list is necessary for a paired coefficient comparison.
  # Distinguish the focal association with the regional map from the
  # coefficient on a local peak in the larger models.
  old_fit <- fread(file.path(original,path,"clustered_slopes.tsv"))
  new_fit <- fread(file.path(revised,path,"clustered_slopes.tsv"))
  model_differences[[label]] <- measurement_changes(old_fit,new_fit,c("map","rule","model","term"),
                                      c("n","chromosomes","estimate","se","p","lo","hi","own_any_coef"))
}
sites <- rbindlist(membership,idcol="input")
changes <- rbindlist(gene_differences,idcol="input")
models <- rbindlist(model_differences,idcol="input")
print(sites)
print(models[measure=="estimate",.(slopes=.N,changed=sum(change!=0),max_abs=max(abs(change))),by=input])
write_precise(sites,file.path(summary_dir,"rna_neighborhoods.tsv"))
write_precise(changes,file.path(summary_dir,"rna_changed_genes.tsv"))
write_precise(models,file.path(summary_dir,"rna_slopes.tsv"))
cat("Saved gene and model differences in",summary_dir,"\n")
