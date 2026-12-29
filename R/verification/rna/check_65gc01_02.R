# From research/R   Rscript verification/rna/check_65gc01_02.R
source("verification/rna/gst_checks.R")
checks <- arrays <- diagnostics <- list()
checks$release <- check_gst(old_runs,"age_table_summary.tsv",read_gst("age_table_summary.tsv"),c("genotype","set"))
sample_ref <- ref_gst(old_runs,"age_samples.tsv")
verify <- read_gst("age_refits.tsv")
for (g in c("ctrl","mut")) {
  dir <- file.path(run_tables,"age_models",g)
  s <- sample_ref[sample_ref$genotype==g,]
  version <- paste0("age",g)
  keys <- read_gst("regions.rds",dir)
  raw <- read_gst(paste0("raw_",version,".rds"))$raw
  lab <- read_results(version)
  j <- match(peak_key(keys),peak_key(lab))
  stopifnot(!anyNA(j),!anyDuplicated(j),length(j)==nrow(lab))
  label <- lab[j,]
  lab_call <- ifelse(label$FDR<.05,-sign(label$Fold),0)
  arrays[[g]] <- part4(paste(g,"exported labels"),keys$call,lab_call)
  for (stem in c("models","within260404","scale")) {
    file <- paste0("age_run_",stem,"_",g,".tsv")
    checks[[file]] <- check_gst(old_runs,file,read_gst(file),tol=if(stem=="within260404") 1e-10 else 1e-8)
  }
  # Set the rows of every model from the original sample table,
  # compare the entire design matrix, factor orientation and counts.
  apr <- s$run==260404 & s$age=="young"
  sep <- s$run==250917
  p90 <- s$run==250724
  early <- s$run==260226
  sets <- list(M0=rep(TRUE,nrow(s)),M1=rep(TRUE,nrow(s)),A=sep|apr,B=early|apr,C=sep|p90,D=sep|early)
  pos <- list(M0=s$age=="adult",M1=s$age=="adult",A=sep,B=early,C=sep,D=sep)
  mean_factor <- 1/s$diffbind_factor
  normalized <- read.csv(table_file(version,TRUE),row.names=1,check.names=FALSE)
  secondary <- vapply(normalized[s$column],function(x) 1/min(x[x>0]),0)
  for (id in c(names(sets),"verify_M0","verify_B","verify_C")) {
    fit <- read_gst(paste0(id,".rds"),dir)
    base <- sub("^verify_","",id)
    use <- sets[[base]]
    design <- cbind(1,as.integer(pos[[base]][use]))
    if (base=="M1") design <- model.matrix(~factor(s$run)+factor(s$age,levels=c("young","adult")))
    size <- if (id==base) mean_factor[use]/mean(mean_factor) else secondary[use]
    tag <- paste(g,id)
    arrays[[paste(tag,"library")]] <- part4(paste(tag,"libraries"),rownames(fit$design),s$column[use])
    arrays[[paste(tag,"design")]] <- part4(paste(tag,"design"),fit$design,design)
    arrays[[paste(tag,"size")]] <- part4(paste(tag,"size"),fit$factors,size,1e-12)
    if (base!=id) {
      initial <- read_gst(paste0(base,".rds"),dir)
      arrays[[paste(tag,"labels")]] <- part4(paste(tag,"independent labels"),fit$counts$call,initial$counts$call)
    }
    if (base=="M0") {
      for (field in c("pvalue","padj")) {
        fit_values <- fit$counts[[field]]
        reported <- if(field=="pvalue") label$p.value else label$FDR
        fitted <- ifelse(is.na(fit_values),1,fit_values)
        delta <- abs(reported-fitted)
        fail <- which(delta>abs(reported)*1e-8)
        worst <- which.max(delta)
        diagnostics[[paste(tag,field)]] <- data.frame(genotype=g,model=id,quantity=field,
          above_tolerance=length(fail),missing_in_fit=sum(is.na(fit_values)),max_abs=max(delta),
          first=fail[1],largest=worst,peak=peak_key(keys[worst,]),observed=fitted[worst],
          released=reported[worst],decision=sum((fitted<.05)!=(reported<.05)))
      }
    }
  }
}
fixed <- verify[c("calls","pos","neg","different_vs_lab","negative_overlap_adult")]
arrays$independent <- part4("independent contrasts and age overlap",as.numeric(t(fixed)),c(
  13752,10930,2822,0,NA, 0,0,0,NA,NA, 6958,180,6778,NA,5152,
  33767,23117,10650,4,NA, 0,0,0,NA,NA, 1033,3,1030,NA,982))
diagnosis <- do.call(rbind,diagnostics)
arrays$max <- part4("age_run log maximum q discrepancy",
  signif(subset(diagnosis,model=="M0" & quantity=="padj")$max_abs,7),c(.0005762047,.1219915))
print(diagnosis)
write_precise(diagnosis,file.path(gst_checks,"65gc01_release.tsv"))
finish_gst(checks,"c01_02")
finish_arrays(arrays,"c01_02_models")
