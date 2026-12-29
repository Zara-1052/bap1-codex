# 65_gst_young/section_65gy08_aligned_windows.R
# Do the age-specific contrasts persist if only aligned ends contribute?
# Unit    An adult or P13 window with paired-end featureCounts measurements.
# Inputs  65gy04 paired counts, whole-chromosome totals and full library sizes.
# Outputs 65_gst_young/tables/ p13win_calls.tsv, fc_adult_calls.tsv, fc_fits/*.rds.
# From research/R in R_env run
# Rscript 65_gst_young/section_65gy08_aligned_windows.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
source("65_gst_young/count_models.R")
libraries <- read_gst("fc_libraries.tsv",young_tables)
measurements <- read_gst("fc_counts.rds",young_tables)
folder <- file.path(young_tables,"fc_fits")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
selection <- Sys.getenv("GST_FC_SET","both")

# 1. The same adult and P13 comparisons are tested on the P13
# windows. Hold one count matrix fixed while changing only the
# exposure. FeatureCounts uses all autosomes and chromosome X.
if (selection %in% c("both","p13")) {
  x <- measurements$p13
  d <- libraries[match(colnames(x),libraries$lib),]
  stopifnot(identical(d$lib,colnames(x)))
  print(table(d$grp,d$genotype))
  rows <- list()
  for (scale in c("diffbind","fc_q15")) {
    depth <- if(scale=="diffbind") d$diffbind_libsize else d$tot_autX
    for (label in c("adult14_cond","adult14_run_cond","P13_cond")) {
      use <- if (label=="P13_cond") d$grp=="P13" else d$grp %in% c("a250724","a250917")
      run <- if (label=="adult14_run_cond") d$run[use] else NULL
      name <- paste("p13",scale,label,sep="_")
      fit <- lab_wald(x[,use],depth[use],d$genotype[use],run)
      saveRDS(fit,file.path(folder,paste0(name,".rds")))
      r <- fit$table
      keep <- r$padj<threshold
      rows[[name]] <- data.frame(region_set="lab P13 windows (autosomal)",libsize=scale,design=label,
          n_tested=nrow(r),calls=sum(keep),up=sum(keep & r$lfc>0),down=sum(keep & r$lfc<0),min_padj=min(r$padj))
      print(rows[[name]])
      rm(fit,r)
      invisible(gc())
    }
  }
  write_precise(do.call(rbind,rows),file.path(young_tables,"p13win_calls.tsv"))
}

# 2. Compare the adult full peaks in each run and with the pooled
# adult design. Each q family excludes its own all-zero rows.
if (selection %in% c("both","adult")) {
  x <- measurements$adult
  d <- libraries
  stopifnot(identical(colnames(x),d$lib))
  groups <- list(P13=d$grp=="P13",september=d$grp=="a250917",adult=d$grp %in% c("a250724","a250917"),
                 adjusted=d$grp %in% c("a250724","a250917"),P12=d$grp=="P12")
  labels <- c(P13="P13 5v5 ~cond",september="adult 250917 5v5 ~cond",adult="adult 7v7 ~cond (lab design)",
              adjusted="adult 7v7 ~run + cond",P12="P12 2v2 ~cond")
  rows <- list()
  for (name in names(groups)) {
    use <- groups[[name]]
    run <- if (name=="adjusted") d$run[use] else NULL
    fit <- lab_wald(x[,use],d$tot_autX[use],d$genotype[use],run)
    r <- fit$table
    saveRDS(fit,file.path(folder,paste0("adult_",name,".rds")))
    called <- r$padj<threshold
    lab <- measurements$regions$FDR[fit$keep]<threshold
    rows[[name]] <- data.frame(test=labels[[name]],n_tested=nrow(r),calls=sum(called),
        pos=sum(called & r$lfc>0),neg=sum(called & r$lfc<0),min_padj=min(r$padj),
        shared_with_lab=sum(called & lab),lab_calls=sum(lab))
    print(rows[[name]])
  }
  write_precise(do.call(rbind,rows),file.path(young_tables,"fc_adult_calls.tsv"))
}
cat("Saved",selection,"paired-end tests in",young_tables,"\n")
