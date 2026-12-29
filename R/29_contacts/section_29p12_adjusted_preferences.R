# 29_contacts/section_29p12_adjusted_preferences.R
# Does the within-promoter H3K27me3 association survive adjustment for activity and neighborhood?
# Unit    a partner conditional on its own promoter, with equal total weight per promoter
# Inputs  29p07 partner signals and 29p08 ICE O/E and local controls
# Outputs 29_contacts/tables/ pif_regressions_*, model rows, designs and omission coefficients
# Working directory research/R
# Rscript 29_contacts/section_29p12_adjusted_preferences.R

library(data.table)
setDTthreads(1L)
source("29_contacts/partner_models.R")
contacts <- contact_measurements()

# 29p12.1  Inspect one promoter and a single-predictor slope ----
# With only me3 change in the model, subtract the promoter mean of
# that change and of log2(1 + adult O/E). Weight each residual pair
# by the inverse number of eligible partners of its promoter.
training <- partner_sites("training")
measured <- contact_matrix(training,contacts,"ice")
p7 <- training[panel=="P7"]
p7[,members:=.N,by=cluster]
p7 <- p7[members>=2L]
value <- log2(1+measured[p7$site,"oe","adult","ctrl_M1"])
p7[,x:=(me3_d-mean(me3_d))/sqrt(.N),by=cluster]
p7[,y:=value]
p7[,y:=(y-mean(y))/sqrt(.N),by=cluster]
print(p7[cluster=="chr1_1297",.(cluster,partner,me3_d,members,x,y)])
example <- sum(p7$x*p7$y)/sum(p7$x^2)
cat("First adult control ICE slope",example,"\n")

# 29p12.2  Rebuild the eligible population for each adjustment set ----
# Missing PC1 or DNA can reduce a promoter to a singleton. Drop it
# only for that particular design. The expanded models include the
# change in PC1, which shares data with the Hi-C outcomes.
for (group in scopes) {
  d <- partner_sites(group)
  ice <- contact_matrix(d,contacts,"ice")
  terms <- partner_design(d)
  responses_all <- model_outcomes(ice)
  summaries <- audits <- fits <- list()
  for (kind in panels) {
    variables <- model_terms(kind)
    for (model in names(variables)) {
      fields <- c("me3_d",variables[[model]])
      design <- as.matrix(terms[,..fields])
      usable <- which(d$panel==kind)
      membership <- d[usable,.(cluster,key,site,chrom)]
      membership[,complete:=complete.cases(design[usable,,drop=FALSE])]
      membership[,retained:=sum(complete),by=cluster]
      membership[,included:=complete & retained>=2L]
      keep <- membership[included==TRUE,site]
      promoters <- d$cluster[keep]
      chrom <- d$chrom[keep]
      x <- within_promoter(design[keep,,drop=FALSE],promoters)
      y <- within_promoter(matrix(responses_all[keep,,,,drop=FALSE],nrow=length(keep)),promoters)
      stopifnot(max(abs(rowsum(x,promoters)))<1e-10,max(abs(rowsum(y,promoters)))<1e-10)
      fit <- fit_within(x,y)
      omission <- omit_chromosome(x,y,chrom)
      id <- paste(kind,model)
      audits[[id]] <- cbind(panel=kind,model=model,membership)
      fits[[id]] <- list(site=keep,predictors=x,slopes=fit$slopes,
                         partial_error=fit$partial_error,omitted=omission)
      if (group=="training" && kind=="P7" && model=="alone")
        stopifnot(abs(example-fit$slopes["me3_d","oe","adult","ctrl_M1"])<1e-12)

      # 29p12.3  Contrast independently estimated slopes across animals ----
      # A slope has log2(1+O/E) units per one predictor unit. It is
      # distinct from the high-versus-low partner ratio in 29p11.
      for (name in fields[fields %in% reported]) {
        joined <- age_and_region(fit$slopes[name,,,],omission[,name,,])
        count <- data.table(panel=kind,model=model,predictor=name,n=length(keep),
               n_prom=uniqueN(promoters),n_sites=uniqueN(d$id[keep]),nchrom=uniqueN(chrom))
        summaries[[paste(id,name)]] <- cbind(count,joined)
      }
    }
  }
  table <- rbindlist(summaries)
  print(table[readout=="oe" & predictor=="me3_d",.(panel,model,n,n_prom,early_effect,
        adult_effect,adult_low,adult_high,jack_adult_low,jack_adult_high)])
  write_precise(table,file.path(p7_tables,paste0("pif_regressions_",group,".tsv.gz")))
  fwrite(rbindlist(audits),file.path(p7_tables,paste0("pif_model_rows_",group,".tsv.gz")),sep="\t")
  saveRDS(fits,file.path(p7_tables,paste0("pif_fits_",group,".rds")))
  cat("Saved model memberships, omissions and coefficients for",group,"\n")
}
