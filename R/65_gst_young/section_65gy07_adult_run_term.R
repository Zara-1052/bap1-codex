# 65_gst_young/section_65gy07_adult_run_term.R
# Does adjusting for sequencing date change the laboratory's adult calls?
# Unit    One August region in the 14 original adult libraries.
# Inputs  65gy04 independent reconstruction of August counts and size factors.
# Outputs 65_gst_young/tables/ lab_counts_run_term.tsv, lab_depth_tests.tsv,
#         lab_fits/*.rds with observed, fitted and excluded site values.
# From research/R in R_env run
# Rscript 65_gst_young/section_65gy07_adult_run_term.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
source("65_gst_young/count_models.R")
folder <- file.path(young_tables,"lab_fits")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
x <- read_gst("fc_counts.rds",young_tables)$lab
factor <- read_gst("lab_factors.tsv",young_tables)
sizes <- read_gst("fc_sizefactors.tsv",young_tables)
lab <- read_results("aug")
j <- match(rownames(x),peak_key(lab))
stopifnot(!anyNA(j),!anyDuplicated(j),length(j)==nrow(lab),identical(factor$lib,colnames(x)))
lab <- lab[j,]
condition <- ifelse(grepl("mut",colnames(x)),"mut","ctrl")
run <- ifelse(colnames(x) %in% c("S47ctrl1","S48mut1","S49ctrl2","S50mut2"),"r250724","r250917")
print(table(run,condition))
depth <- sizes$diffbind_libsize[match(colnames(x),sizes$lab)]

# 1. Compare estimated library exposures with the exact measured
# MAPQ-filtered total. Each is centered to mean one before fitting.
# Use both a local and a requested parametric dispersion trend.
labels <- c(condition="lab counts, ~cond (lab design)",adjusted="lab counts, ~run + cond",
  parametric="lab counts, ~cond, fitType parametric",adjusted_parametric="lab counts, ~run + cond, fitType parametric",
  measured="lab counts, ~cond, measured MAPQ depth")
summary <- diagnostics <- list()
for (name in names(labels)) {
  trend <- if(endsWith(name,"parametric")) "parametric" else "local"
  dates <- if(startsWith(name,"adjusted")) run else NULL
  exposure <- if(name=="measured") depth else factor$f
  result <- lab_wald(x,exposure,condition,dates,trend)
  saveRDS(result,file.path(folder,paste0(name,".rds")))
  region <- lab[result$keep,]
  fit <- result$table
  stopifnot(identical(peak_key(region),fit$rid))
  selected <- fit$padj<threshold
  released <- region$FDR<threshold
  shared <- selected & released
  autosomal <- region$seqnames %in% autosomes
  summary[[name]] <- data.frame(model=labels[[name]],calls=sum(selected),
    up=sum(selected & fit$lfc>0),down=sum(selected & fit$lfc<0),
    calls_aut=sum(selected & autosomal),up_aut=sum(selected & autosomal & fit$lfc>0),
    down_aut=sum(selected & autosomal & fit$lfc<0),lab_calls=sum(released),
    shared_with_lab=sum(shared),lab_retained_frac=sum(shared)/sum(released),
    sign_agree_shared=mean(sign(fit$lfc[shared])==sign(region$Fold[shared])),
    cor_padj_log10_vs_lab=cor(log10(fit$padj+1e-300),log10(region$FDR+1e-300)))
  # Reproducing the call labels is a weaker statement than
  # reproducing the p values. Keep both diagnostics for the reader.
  diagnostics[[name]] <- data.frame(model=name,n=nrow(fit),filtered=sum(fit$filtered),
    missing_p=sum(is.na(fit$pvalue)),max_p_gap=max(abs(fit$pvalue-region$p.value),na.rm=TRUE),
    max_q_gap=max(abs(fit$padj-region$FDR)),mismatches=sum(selected!=released))
  print(summary[[name]])
}
write_precise(do.call(rbind,summary),file.path(young_tables,"lab_counts_run_term.tsv"))
write_precise(do.call(rbind,diagnostics),file.path(young_tables,"lab_depth_tests.tsv"))
cat("Saved the adult models and library exposure comparison in",young_tables,"\n")
