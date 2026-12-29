# 65_gst_runs/section_65gc02_age_evidence.R
# What do the age and date models identify in each genotype?
# Unit    A region measured in one or both age groups.
# Inputs  65ga03 and 06 integers and exposure, 65gc01 six primary fits and
#         three independent fits per genotype, plus both laboratory releases.
# Outputs 65_gst_runs/tables/ age_table_summary.tsv, age_omissions.tsv,
#         age_run_models_*.tsv, age_run_scale_*.tsv, age_run_within260404_*.tsv,
#         age_refits.tsv, age_exceptions.tsv and age_sharing.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65gc02_age_evidence.R

source("65_gst_runs/input_tables.R")
samples <- read_gst("age_samples.tsv")
models <- c(M0="M0 ~age (lab reproduction)",M1="M1 ~run+age (age within 260404 only)",
  A="A 250917 adult x5 vs 260404 P12 x2 (age+run)",B="B 260226 P13 x5 vs 260404 P12 x2 (run, same age)",
  C="C 250917 adult x5 vs 250724 P90 x2 (run, both adult)",D="D 250917 adult x5 vs 260226 P13 x5 (age+run)")
write_age <- function(x,file) write_precise(as.data.frame(data.table::rbindlist(x)),file.path(run_tables,file))
release <- checks <- differences <- omitted <- sharing <- list()

# 1. Trace one age call with the exported row number and coordinates.
# The normalized matrix and summary are in different orders. The
# reported Fold is shrunken and age-reversed relative to our fits.
for (g in c("ctrl","mut")) {
  version <- paste0("age",g)
  folder <- file.path(run_tables,"age_models",g)
  metadata <- samples[samples$genotype==g,]
  raw <- read_gst(paste0("raw_",version,".rds"))$raw
  regions <- read_gst("regions.rds",folder)
  lab <- read_results(version)
  lab <- lab[regions$exported_row,]
  stopifnot(identical(peak_key(lab),peak_key(regions)),identical(colnames(raw),metadata$column))
  print(head(regions[regions$call!=0,]))
  agreement <- mean(sign(lab$Fold)==sign(lab$Conc_adult-lab$Conc_young))
  masks <- list(all=rep(TRUE,nrow(lab)),autosomes=lab$seqnames %in% autosomes)
  for (set in names(masks)) {
    use <- masks[[set]]
    release[[paste(g,set)]] <- data.frame(genotype=g,set,n=sum(use),
      fold_is_adult_minus_young=agreement>.5,sign_agreement_with_Conc=agreement,
      calls=sum(regions$call[use]!=0),adult_higher=sum(regions$call[use]>0),young_higher=sum(regions$call[use]<0),
      median_lfc_adult_minus_young=median(regions$adult_fold[use]),
      median_Conc_adult_minus_young=median(lab$Conc_adult[use]-lab$Conc_young[use]))
  }

  # 2. The April adult is the only adult sequenced alongside the
  # early samples. Compare that library with the two P12 samples.
  # Here W uses the fitted full-sample exposures renormalized to
  # mean one. 65gc03 also computes W directly from the CSV.
  m0 <- read_gst("M0.rds",folder)
  norm <- sweep(raw,2,m0$factors,"/")
  adult <- metadata$age=="adult" & metadata$run==260404
  early <- metadata$age=="young" & metadata$run==260404
  stopifnot(sum(adult)==1L,sum(early)==2L)
  w <- log2(norm[,adult]+1)-log2(rowMeans(norm[,early])+1)
  strong <- rowMeans(norm)>=10
  m1 <- read_gst("M1.rds",folder)
  groups <- list("all regions"=masks$all,"mean norm count >= 10"=strong,
    "lab adult-higher calls"=regions$call==1,"lab young-higher calls"=regions$call== -1,
    "M1 adult-higher calls"=m1$counts$call==1,"M1 young-higher calls"=m1$counts$call== -1)
  within <- list()
  for (id in names(groups)) {
    i <- groups[[id]]
    x <- regions$adult_fold[i]
    y <- w[i]
    full <- id %in% names(groups)[1:2]
    within[[id]] <- data.frame(genotype=g,set=id,n=sum(i),frac_W_positive=mean(y>0),
      median_W=median(y),slope_W_on_labfold=if (full) unname(coef(lm(y~x))[2]) else NA_real_,
      r_W_labfold=if (full) cor(x,y) else NA_real_)
  }
  write_age(within,paste0("age_run_within260404_",g,".tsv"))
  saveRDS(data.frame(W=w,strong),file.path(folder,"within.rds"))

  # 3. Untested rows in the original summary were assigned p = q = 1.
  # Preserve missing values in each fit and their counts here. Direction
  # agreement among lab calls does not require a second significant test.
  model_summary <- scale <- list()
  for (id in names(models)) {
    fit <- read_gst(paste0(id,".rds"),folder)
    r <- fit$counts
    lfc <- r$log2FoldChange
    usable <- is.finite(lfc)
    called <- regions$call!=0
    same <- called & r$call==regions$call
    omitted[[paste(g,id)]] <- data.frame(genotype=g,model=id,n=nrow(r),no_p=sum(is.na(r$pvalue)),
      no_q=sum(is.na(r$padj)),no_effect=sum(!usable),retained=sum(same),lab_calls=sum(called))
    model_summary[[id]] <- data.frame(genotype=g,model=models[[id]],n_regions=nrow(r),calls=sum(r$call!=0),
      calls_pos=sum(r$call>0),calls_neg=sum(r$call<0),median_lfc=median(lfc[usable]),sd_lfc=sd(lfc[usable]),
      r_with_lab_fold=cor(lfc[usable],regions$adult_fold[usable]),
      sign_agree_at_lab_calls=mean(sign(lfc[usable & called])==regions$call[usable & called]),
      frac_lab_calls_called_same=sum(same)/sum(called),
      among_new_agree_unthresholded=mean(sign(regions$adult_fold[r$call!=0])==r$call[r$call!=0]))
    if (id %in% LETTERS[1:4]) {
      scale[[id]] <- data.frame(genotype=g,model=id,sd_lfc_all=sd(lfc[strong],na.rm=TRUE),
            median_abs_lfc_all=median(abs(lfc[strong]),na.rm=TRUE),
            median_abs_lfc_at_lab_calls=median(abs(lfc[called]),na.rm=TRUE))
    }
    if (id %in% c("M0","B","C")) {
      alt <- read_gst(paste0("verify_",id,".rds"),folder)$counts
      checks[[paste(g,id)]] <- data.frame(genotype=g,model=id,n=nrow(r),
        calls=sum(alt$call!=0),pos=sum(alt$call>0),neg=sum(alt$call<0),
        different_vs_first=sum(r$call!=alt$call),different_vs_lab=if(id=="M0") sum(alt$call!=regions$call) else NA,
        negative_overlap_adult=if(id=="C") sum(alt$call<0 & regions$call>0) else NA)
      if (id=="M0") {
        changed <- r$call!=regions$call | alt$call!=regions$call
        differences[[g]] <- data.frame(genotype=rep(g,sum(changed)),regions[changed,c(key,"adult_fold","call","p","q")],
          lfc=lfc[changed],refit_call=r$call[changed],refit_p=r$pvalue[changed],refit_q=r$padj[changed],
          independent_call=alt$call[changed],independent_q=alt$padj[changed])
      }
      if (id=="C") {
        sharing[[g]] <- as.data.frame(table(genotype=rep(g,nrow(r)),lab=regions$call,adult_dates=r$call))
      }
    }
  }
  print(do.call(rbind,model_summary))
  write_age(model_summary,paste0("age_run_models_",g,".tsv"))
  write_age(scale,paste0("age_run_scale_",g,".tsv"))
}
write_age(release,"age_table_summary.tsv")
write_age(omitted,"age_omissions.tsv")
write_age(checks,"age_refits.tsv")
write_age(differences,"age_exceptions.tsv")
write_age(sharing,"age_sharing.tsv")
print(do.call(rbind,checks))
print(do.call(rbind,differences))
cat("Saved age evidence and exception coordinates to",run_tables,"\n")
