# From research/R    Rscript verification/rna/check_65gc06.R
source("verification/rna/gst_checks.R")
checks <- changed <- list()
for (g in c("ctrl","mut")) {
  dir <- file.path(run_tables,"age_models",g)
  region <- read_gst("regions.rds",dir)
  lab <- read_results(paste0("age",g))
  j <- match(peak_key(region),peak_key(lab))
  stopifnot(!anyNA(j),!anyDuplicated(j),length(j)==nrow(lab))
  lab <- lab[j,]
  fit <- read_gst("orientation_young_first.rds",dir)
  call <- ifelse(lab$FDR<.05,sign(lab$Fold),0)
  previous <- read_gst("M0.rds",dir)$counts
  measured <- read_gst("orientation_measured.rds",dir)$counts
  checks[[paste(g,"labels")]] <- part4(paste(g,"all labels"),fit$counts$call,call)
  for (field in c("padj","pvalue")) {
    p <- fit$counts[[field]]
    reported <- if (field=="padj") lab$FDR else lab$p.value
    p[is.na(p)] <- 1
    checks[[paste(g,field)]] <- part4(paste(g,field),p,reported,1e-8,TRUE,cut=.05)
  }
  checks[[paste(g,"factor")]] <- part4(paste(g,"factor agreement across coding"),
          fit$factors,read_gst("orientation_measured.rds",dir)$factors)
  checks[[paste(g,"orientation")]] <- part4(paste(g,"coefficient reference"),fit$design[,2],
                                           as.integer(fit$samples$age=="young"))
  i <- previous$call!= -call | measured$call!= -call
  changed[[g]] <- data.frame(genotype=rep(g,sum(i)),region[i,c(key,"call","q")],
         first=previous$call[i],first_q=previous$padj[i],recovered=measured$call[i],
         recovered_q=measured$padj[i],original_design= -fit$counts$call[i],original_q=fit$counts$padj[i])
}
write_precise(do.call(rbind,changed),file.path(gst_checks,"65gc06_altered.tsv"))
finish_arrays(checks,"c06")
