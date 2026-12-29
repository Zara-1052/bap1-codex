# From research/R in R_env   Rscript verification/rna/replay_65gy_models.R
# The original per-site count model tables in work/scratch were
# retired. Recover the exact tested IDs, coefficients and probability
# families in memory. Keep only the comparisons, never source outputs.
source("verification/rna/gst_checks.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/count_models.R")
original <- new.env()
code <- file.path(old_young,"code")
library_file <- readLines(file.path(code,"de_lib.R"))
stopifnot(!any(grepl("write|saveRDS|unlink|system\\(",library_file)))
eval(parse(text=library_file),original)
original$RES <- file.path(old_young,"results")
original$lib <- original$load_lib()
spec <- readLines(file.path(code,"de_runs.R"))
designs <- spec[grep("^sel <-",spec):(grep("^sets <-",spec)-1L)]
stopifnot(!any(grepl("write|saveRDS|unlink|system\\(",designs)))
eval(parse(text=designs),original)
sets <- strsplit(Sys.getenv("GST_AGE_SETS","adult,p13,p12,union"),",",fixed=TRUE)[[1]]
for (set in sets) {
  x <- gst_counts(set,"q15")
  region <- ref_gst(old_young,paste0("regions_",set,".tsv.gz"))
  stopifnot(identical(region$rid,gst_region(set)$rid),identical(original$lib$track,colnames(x)))
  rownames(x) <- region$rid
  cat(set,nrow(x),"rows,",ncol(x),"columns\n")
  checks <- list()
  for (key in names(original$designs)) {
    spec <- original$designs[[key]]
    d <- original$sel(spec$l)
    selected <- x[,d$track]
    extra <- if(spec$run) d$batch else NULL
    cat(key,"DESeq2",format(Sys.time(),tz="UTC"),"\n")
    expected <- original$deseq_lab(selected,d$diffbind_libsize,d$genotype,extra)
    current <- age_fit(set,key)$table
    checks[[key]] <- compare_sheet(current[names(expected)],as.data.frame(expected),paste(set,key,"DESeq2"),
               atol=0,rtol=0,signed="lfc",hits="padj")
    rm(expected,current)
    geno <- factor(d$genotype,levels=c("ctrl","mut"))
    design <- if(spec$run) model.matrix(~factor(d$batch)+geno) else model.matrix(~geno)
    for (kind in c("lib","TMM")) {
      fit <- original$edger_ql(selected,d$diffbind_libsize,design,coefs=list(geno=ncol(design)),norm=kind)
      current <- age_fit(set,key,kind)
      id <- paste(key,kind)
      checks[[id]] <- compare_sheet(current$tables$geno,as.data.frame(fit$tables$geno),paste(set,id),
               atol=0,rtol=0,signed="logFC",hits="FDR")
      rm(fit,current)
      invisible(gc())
    }
    if (any(!vapply(checks,function(x) all(x$pass),TRUE))) {
      print(head(do.call(rbind,checks)[!do.call(rbind,checks)$pass,]))
    }
  }
  finish_gst(checks,paste0("y03_sites_",set))
}
print(sessionInfo())
