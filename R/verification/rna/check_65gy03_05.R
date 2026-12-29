# From research/R   Rscript verification/rna/check_65gy03_05.R
source("verification/rna/gst_checks.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/count_models.R")
source("65_gst_young/interaction_design.R")
lib <- ref_gst(old_young,"library_table.tsv")
folds <- cohorts(lib)
region_checks <- checks <- list()
# Execution seconds vary and are not a measurement. Remove only time.
for (set in c("adult","p12","p13","union")) {
  file <- paste0("calls_",set,".tsv")
  d <- read_gst(file,young_tables)
  ref <- ref_gst(old_young,file)
  ref$secs <- NULL
  checks[[set]] <- compare_sheet(d[names(ref)],ref,file,c("set","design","method"),atol=1e-8,rtol=1e-8,
       hits="min_fdr")
  region_checks[[set]] <- part4(paste(set,"minimum q"),d$min_fdr,ref$min_fdr,1e-8,TRUE,cut=.05)
  regions <- ref_gst(old_young,paste0("regions_",set,".tsv.gz"))
  x <- gst_counts(set,"q15")
  rownames(x) <- regions$rid
  for (id in names(folds)) {
    smp <- lib[folds[[id]],]
    rows <- smp$track
    selected <- x[,rows,drop=FALSE]
    geno <- factor(smp$genotype,levels=c("ctrl","mut"))
    run <- factor(smp$batch)
    design <- if (endsWith(id,"_run")) model.matrix(~run+geno) else model.matrix(~geno)
    for (method in c("DESeq2","lib","TMM")) {
      fit <- age_fit(set,id,method)
      prefix <- paste(set,id,method)
      region_checks[[paste(prefix,"libraries")]] <- part4(paste(prefix,"libraries"),rownames(fit$design),rows)
      region_checks[[paste(prefix,"design")]] <- part4(paste(prefix,"design"),fit$design,design)
      if (method=="DESeq2") {
        use <- apply(selected,1,max)>=1
        size <- smp$diffbind_libsize/mean(smp$diffbind_libsize)
        ids <- fit$table$rid
        region_checks[[paste(prefix,"exposure")]] <- part4(paste(prefix,"exposure"),fit$size,size)
      } else {
        exposure <- if(method=="lib") edgeR::DGEList(selected,lib.size=smp$diffbind_libsize) else
                     edgeR::calcNormFactors(edgeR::DGEList(selected),method="TMM")
        use <- edgeR::filterByExpr(exposure,design=design)
        ids <- fit$tables$geno$rid
        region_checks[[paste(prefix,"library size")]] <- part4(paste(prefix,"library size"),
                  fit$size$lib.size,exposure$samples$lib.size)
        region_checks[[paste(prefix,"factor")]] <- part4(paste(prefix,"factor"),
                  fit$size$norm.factors,exposure$samples$norm.factors)
      }
      region_checks[[paste(prefix,"filter")]] <- part4(paste(prefix,"filter"),fit$keep,use)
      region_checks[[paste(prefix,"IDs")]] <- part4(paste(prefix,"IDs"),ids,regions$rid[use])
    }
  }
}
interactions <- read_gst("interaction_adult.tsv",young_tables)
checks$joint <- check_gst(old_young,"interaction_adult.tsv",interactions,c("norm","contrast"),tol=1e-8,hits="min_fdr")
region_checks$minimums <- part4("joint minimum q",interactions$min_fdr,
                     ref_gst(old_young,"interaction_adult.tsv")$min_fdr,1e-8,TRUE,cut=.05)
# Check the design and every numerical contrast against the
# original algebra without executing its data loading or writing.
old <- readLines(file.path(old_young,"code/interaction.R"))
start <- grep("^lib\\[, g := fifelse",old)
end <- grep("^rows <- ",old)
stopifnot(length(start)==1,length(end)==1)
suppressPackageStartupMessages(library(data.table))
ref <- new.env()
ref$lib <- as.data.table(lib)
ref$lib[,batch:=as.character(batch)]
definition <- old[start:(end-1L)]
definition <- definition[!startsWith(definition,"X <- load_counts")]
stopifnot(!any(grepl("write|saveRDS|unlink|source\\(",definition)))
eval(parse(text=definition),ref)
for (norm in c("lib","TMM")) {
  fit <- read_gst(paste0("interaction_",norm,".rds"),young_tables)
  region_checks[[paste(norm,"matrix")]] <- part4(paste(norm,"interaction design"),fit$design,ref$des)
  region_checks[[paste(norm,"weights")]] <- part4(paste(norm,"interaction weights"),
                    do.call(rbind,fit$contrasts),do.call(rbind,ref$C))
}
finish_gst(checks,"y03_05")
finish_arrays(region_checks,"y03_05_models")
