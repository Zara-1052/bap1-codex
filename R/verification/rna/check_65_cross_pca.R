# Rscript verification/rna/check_65_cross_pca.R (mariner_env).
source("verification/rna/crossmark_checks.R")
sc <- subset(read_cross("pca_scores.tsv"),coordinate=="lab")
parts <- split(sc,sc[c("analysis","method","subset")],drop=TRUE)
orientation <- list()
for (s in parts) {
  name <- s$analysis[1]
  selection <- s$subset[1]
  if (s$method[1]=="floor") {
    name <- if (name=="K27ac_inK27me3") "4H" else "4C"
    selection <- if (selection=="all_tested") "all" else "lab_sig"
  }
  stem <- paste(name,selection,sep="_")
  expected <- rows65(stem)
  s <- s[match(expected$sample,s$sample),]
  for (axis in c("PC1","PC2","PC3")) {
    factor <- sign(sum(s[[axis]]*expected[[axis]]))
    s[[axis]] <- s[[axis]]*factor
    orientation[[length(orientation)+1L]] <- data.frame(stem,axis,factor)
  }
  check(s[names(expected)],expected,stem,atol=1e-9,rtol=1e-9)
}
write_precise(do.call(rbind,orientation),file.path("verification/rna",paste0("65_cross_axes",Sys.getenv("CHECK_SUFFIX",""),".tsv")))
p <- subset(read_cross("pca_summary.tsv"),coordinate=="lab")
x <- subset(p,method=="cpm" & pc<=2)
x <- round65(x,c("var_explained","abs_r_genotype","r2_collection_date"),3)
expected <- read_cross("pca_check.tsv",audit)
check(x[names(expected)],expected,"auditor components",key=c("analysis","subset","pc"))
x <- subset(p,method=="floor")
x$panel <- ifelse(x$analysis=="K27ac_inK27me3","4H","4C")
x$sites <- ifelse(x$subset=="all_tested","all","lab_sig")
x$var_pct <- round(100*x$var_explained,1)
x$r2_date <- round(x$r2_collection_date,3)
x$abs_r_genotype <- round(x$abs_r_genotype,3)
x$perfect_genotype_split <- x$genotype_perfectly_separated
expected <- read_cross("pca_verify.tsv",review)
check(x[names(expected)],expected,"verifier components",key=c("panel","sites","pc"))

# Inspect all four surviving source dumps including the truncated
# pv.plotPCA prefix. The archived defaults used R 4.4.2 and DiffBind 3.16.
z <- readRDS(file.path(cross,"package_source.rds"))
check(data.frame(v=unname(z$version)),data.frame(v=c("3.16.0","1.46.0","4.4.0")),"software")
function_files <- c("dba.plotPCA"="dba_plotPCA","pv.plotPCA"="plotPCA","pv.getPlotData"="pv_getPlotData","pv.pcmask"="pv_pcmask")
for (fn in names(function_files)) {
  src <- readLines(file.path(study,"verify/logs",paste0(function_files[fn],"_source.log")))
  start <- grep("^function ",src)[1L]
  reference <- trimws(src[start:max(which(nzchar(trimws(src))))])
  observed <- trimws(z$definitions[[fn]])
  check(data.frame(text=observed[seq_along(reference)]),data.frame(text=reference),fn)
}
calls <- read.delim(file.path(cross,"results_calls.tsv"))
src <- trimws(readLines(file.path(study,"verify/logs/diffbind_results_calls.log")))
expected <- src[grepl("::results|independentFiltering",src)]
check(data.frame(call=trimws(calls$code)),data.frame(call=expected),"namespace results calls")
source_phrases <- trimws(readLines(file.path(study,"logs/diffbind_internals.log")))
terms <- source_phrases[nzchar(source_phrases) & !grepl("^(==|---)",source_phrases)]
observed <- trimws(unlist(z$definitions,use.names=FALSE))
check(data.frame(line=terms[match(terms,observed,nomatch=0L)>0]),data.frame(line=terms),"dispersion and shrinkage branches")
labels <- read_cross("lab_pca_labels.tsv")
check(labels[c("pc1_percent","pc2_percent","control_points","mutant_points","lab_all_site_pdf")],
      data.frame(pc1_percent=c(81,73),pc2_percent=c(5,9),control_points=c(4,5),mutant_points=c(4,5),
        lab_all_site_pdf=FALSE),"visual transcription 4C and 4H")
report_cross("pca")
