# 29_coding/section_29c20_legacy_comparison.R
# How do historical RefSeq results compare to directly counted H3K27me1 changes?
# Unit    One reported RefSeq interval or reciprocally matched gene, with model-specific omissions.
# Inputs  29c01 release counts, 29c03–07 links and 29c13 H3K27me1 estimates.
# Outputs 29_coding/tables/ coding_release_correlations.tsv, directions and fitted cohorts.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c20_legacy_comparison.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_comparisons.R")
out <- coding_tables
releases <- fread(file.path(out,"h3k27me1_versions.tsv"))
baseline <- releases[version=="v2" & subset=="auto"]
models <- fread(file.path(out,"coding_me1_overview.tsv"))$model

# 29c20.1  Revisit the reported autosomal cohort ----
# For the original RefSeq spans compare the identical intervals.
# The newer coding spans have only the one-to-one reciprocal links
# from 29c07. Count every historical match before the coverage filter.
compare <- function(model) {
  d <- gene_table("me1",model)
  if (startsWith(model,"ref_")) {
    if (!startsWith(model,"ref_clean"))
      stopifnot(nrow(d)==baseline$n,sum(d$up)==baseline$up,sum(d$down)==baseline$down)
    chosen <- list(all=d$reported,nr_only=d$reported & d$nr_only,
                   with_coding=d$reported & d$coding_member)
  } else chosen <- list(at_least_80pct=d$reported %in% TRUE)
  estimates <- directions <- identifiers <- list()
  for (region in names(chosen)) {
    v <- d[chosen[[region]]]
    z <- v[is.finite(logFC)]
    key <- data.table(model=model,region=region,n_historical=nrow(v),n_excluded=nrow(v)-nrow(z))
    identifiers[[region]] <- v[,.(id,Fold,FDR,logFC,q)]
    result <- gene_association(z$Fold,z$logFC,z$chrom)
    estimates[[region]] <- cbind(key,result$summary)

    # 29c20.2  Separate the earlier direction from the current sign ----
    # A gain and a loss each require q < 0.05 under their own
    # multiple-testing population. Keep the remaining sites too.
    sets <- list(all=rep(TRUE,nrow(z)),archived_loss=z$Fold<0 & z$FDR<.05,
                 archived_gain=z$Fold>0 & z$FDR<.05,archived_other=z$FDR>=.05)
    for (name in names(sets)) {
      selected <- sets[[name]]
      t <- z[selected]
      counts <- t[,.(n=.N,neg=sum(logFC<0),pos=sum(logFC>0),down=sum(logFC<0 & q<.05),
                up=sum(logFC>0 & q<.05),old_median=median(Fold),new_median=median(logFC))]
      directions[[paste(name,region)]] <- cbind(key,selection=name,counts)
    }
  }
  list(tests=rbindlist(estimates),direction=rbindlist(directions),members=identifiers)
}

# 29c20.3  Compare all ten annotated interval and model choices ----
# The chromosome-omission estimates test how well the previous
# call predicts an effect in an entire chromosome left out of fitting.
primary <- compare(primary_model)
print(primary$tests)
print(primary$direction)
results <- setNames(lapply(models,function(model) if (model==primary_model) primary else compare(model)),models)
summary <- rbindlist(lapply(results,"[[","tests"))
print(summary[,.(model,region,n,pearson,rho,R2cv,opposite)])
write_precise(summary,file.path(out,"coding_release_correlations.tsv"))
write_precise(rbindlist(lapply(results,"[[","direction")),file.path(out,"coding_release_direction.tsv"))
saveRDS(lapply(results,"[[","members"),file.path(out,"coding_release_members.rds"))
cat("Saved all paired historical and current estimates in",out,"\n")
