# From research/R run   Rscript verification/rna/check_16cd.R
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results"
out <- "16_external_rna"
test <- "/data2/codex/work/scratch/perturbation_rna/implementation_stage_check/results"
checks <- list()
for (stage in c("full","implementation_check","fans_provisional","fans_confirmed","TRAP_KD")) {
  current <- if (stage == "full") file.path(out,"tables") else file.path(out,"stages",stage)
  reference <- switch(stage,full = ref,implementation_check = test,file.path(ref,"stages",stage))
  for (file in c("public_alignment_qc.tsv","body_count_qc.tsv","orientation.tsv")) {
    label <- paste(stage,file)
    checks[[label]] <- compare_sheet(file.path(current,file),file.path(reference,file),label)
  }
}
# For 4-run test and 44-run complete analyses compare every count. The
# original stage snapshots store only QC, orientation and downstream products.
files <- c(paste0("star_counts_",c("unstranded","R1sense","R2sense","primary")),
           "body_counts_body","body_features_body","body_counts_introns","reference_intronic_decile_annotation",
           paste0("reference_intronic_deciles_",c("sense","opposite","soft_clipped",
                                                 "insertion","overlap","no_clip_or_insertion")))
for (name in files) {
  file <- paste0(name,".tsv.gz")
  cat(file,"\n")
  measured <- data.table::fread(file.path(out,"tables",file),data.table = FALSE,nThread = 1)
  previous <- data.table::fread(file.path(ref,file),data.table = FALSE,nThread = 1)
  checks[[name]] <- compare_sheet(measured,previous,name,key = NULL,atol = 0,rtol = 0)
  small <- data.table::fread(file.path(test,file),data.table = FALSE,nThread = 1)
  label <- paste("implementation",name)
  checks[[label]] <- compare_sheet(measured[names(small)],small,label,key = NULL,atol = 0,rtol = 0)
}
write_checks(do.call(rbind,checks),"verification/rna/16cd.tsv")
