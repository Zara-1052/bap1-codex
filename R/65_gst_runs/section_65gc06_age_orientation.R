# 65_gst_runs/section_65gc06_age_orientation.R
# Can reversing the design coding or recovering the exact BAM depth explain the age-table discrepancies?
# Unit    Each exported age-table peak in one genotype.
# Inputs  65ga02 MAPQ 15 depth, 65ga03 integers, 65gc01 age fit and interval order.
# Outputs 65_gst_runs/tables/age_models/*/orientation_*.rds and age_orientation_*.tsv.
# From research/R in diffbind run
# Rscript 65_gst_runs/section_65gc06_age_orientation.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/negative_binomial.R")
library_size <- read_gst("library_size.tsv")
labels <- read_gst("export_columns.tsv")
genotypes <- strsplit(Sys.getenv("GST_GENOTYPE","ctrl,mut"),",",fixed=TRUE)[[1]]
for (g in genotypes) {
  folder <- file.path(run_tables,"age_models",g)
  version <- paste0("age",g)
  x <- read_gst(paste0("raw_",version,".rds"))
  sheet <- labels[labels$table==version,]
  key <- read_gst("regions.rds",folder)
  original <- read_gst("M0.rds",folder)
  depth <- library_size$diffbind_libsize[match(sheet$track,library_size$track)]
  size <- depth/mean(depth)
  stopifnot(identical(sheet$column,colnames(x$raw)),identical(peak_key(key),peak_key(x$interval)))
  cat(g,"largest factor difference",max(abs(size-original$factors)),"\n")
  print(table(rowSums(x$raw)==0))

  # Change the size-factor source while preserving the first
  # contrast. Then restore the laboratory's young-minus-adult
  # coefficient. Orient all displayed effects to adult minus young.
  results <- list()
  for (name in c("M0","measured","young_first")) {
    reversed <- name=="young_first"
    levels <- if (reversed) c("adult","young") else c("young","adult")
    meta <- data.frame(row.names=sheet$column,age=factor(sheet$age,levels=levels))
    if (name=="M0") {
      fit <- original
    } else {
      fit <- gst_wald(x$raw,meta,~age,c("age",levels[2],levels[1]),size)
      saveRDS(fit,file.path(folder,paste0("orientation_",name,".rds")))
    }
    r <- fit$counts
    signed <- if (reversed) -r$call else r$call
    q <- ifelse(is.na(r$padj),1,r$padj)
    p <- ifelse(is.na(r$pvalue),1,r$pvalue)
    affected <- which(signed!=key$call)
    print(head(data.frame(key[affected,],fitted_p=p[affected],fitted_q=q[affected])))
    results[[name]] <- data.frame(genotype=g,model=name,n=nrow(r),calls=sum(signed!=0),
        adult_higher=sum(signed==1),young_higher=sum(signed== -1),
        changed_vs_release=length(affected),changed_vs_first=sum(signed!=original$counts$call),
        max_p_gap=max(abs(p-key$p)),max_q_gap=max(abs(q-key$q)),missing_p=sum(is.na(r$pvalue)),
        missing_q=sum(is.na(r$padj)))
    print(results[[name]])
    rm(fit,r)
    invisible(gc())
  }
  write_precise(do.call(rbind,results),file.path(run_tables,paste0("age_orientation_",g,".tsv")))
}
cat("Saved measured-depth age analyses in",run_tables,"\n")
