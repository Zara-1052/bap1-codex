# 65_gst_young/section_65gy03_fixed_tests.R
# Does the number of GST changes reflect the age, the tested regions or the replication?
# Unit    One autosomal region in each of eight designs and three model variants.
# Inputs  65ga02 full depths, 65gy01 age sets and 65ga08 MAPQ 15 insert-overlap counts.
# Outputs 65_gst_young/tables/ fits/{set}/ count-model objects and calls_{set}.tsv.
# From research/R in R_env run   Rscript 65_gst_young/section_65gy03_fixed_tests.R

suppressPackageStartupMessages({library(DESeq2);library(edgeR)})
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/count_models.R")
sets <- strsplit(Sys.getenv("GST_AGE_SETS","adult,p13,p12,union"),",",fixed=TRUE)[[1]]
lib <- read_gst("library_size.tsv")
groups <- cohorts(lib)
print(sapply(groups,function(keep) table(lib$genotype[keep])))
cat("DESeq2",as.character(packageVersion("DESeq2")),"edgeR",as.character(packageVersion("edgeR")),"\n")

# 1. Start with the 14 primary adult libraries. Use the same assignment
# when testing the P13 and P12 regions in those adult libraries.
# An adult region is not a substitute for a developmental replicate.
first <- gst_counts(sets[1],"q15")
print(first[1:4,groups$adult14,drop=FALSE])
print(lib[groups$adult14,c("track","genotype","batch","diffbind_libsize")])

# 2. Each method controls FDR within its own set of tested rows. Keep
# the total tested next to each number of calls, gains and losses.
count_calls <- function(q,lfc,method,meta,dispersion=NA_real_) {
  selected <- q<threshold
  data.frame(method,n_ctrl=sum(meta$genotype=="ctrl"),n_mut=sum(meta$genotype=="mut"),
    n_regions=length(q),n_calls=sum(selected),up=sum(selected & lfc>0),
    down=sum(selected & lfc<0),min_fdr=min(q),common_disp=dispersion)
}
for (set in sets) {
  dir.create(fit_dir(set),recursive=TRUE,showWarnings=FALSE)
  measurements <- gst_counts(set,"q15")
  rownames(measurements) <- gst_region(set)$rid
  stopifnot(identical(colnames(measurements),lib$track))
  records <- list()
  for (label in names(groups)) {
    use <- groups[[label]]
    d <- lib[use,]
    x <- measurements[,d$track,drop=FALSE]
    adjust <- endsWith(label,"_run")
    sequencing <- if (adjust) d$batch else NULL
    cat(set,label,"DESeq2",format(Sys.time(),tz="UTC"),"\n")
    model <- lab_wald(x,d$diffbind_libsize,d$genotype,sequencing)
    print(model$design)
    report <- count_calls(model$table$padj,model$table$lfc,"DESeq2_lib(DiffBind)",d)
    saveRDS(model,file.path(fit_dir(set),paste0(label,"_DESeq2.rds")))
    rm(model)
    invisible(gc())

    # 3. Keep the genotype coefficient last under both edgeR designs.
    # Compare the same count matrix with fixed and TMM exposure.
    geno <- factor(d$genotype,levels=c("ctrl","mut"))
    design <- if (adjust) model.matrix(~factor(d$batch)+geno) else model.matrix(~geno)
    rownames(design) <- d$track
    for (method in c("lib","TMM")) {
      fit <- region_ql(x,d$diffbind_libsize,design,method,coefficients=list(geno=ncol(design)))
      test <- fit$tables$geno
      report <- rbind(report,count_calls(test$FDR,test$logFC,paste0("edgeR_QL_",method),d,fit$common_disp))
      saveRDS(fit,file.path(fit_dir(set),paste0(label,"_",method,".rds")))
      rm(fit,test)
      invisible(gc())
    }
    records[[label]] <- data.frame(set,design=label,report)
    print(records[[label]])
  }
  write_precise(do.call(rbind,records),file.path(young_tables,paste0("calls_",set,".tsv")))
  cat("Saved",set,"estimates and filters in",fit_dir(set),"\n")
}
print(sessionInfo())
