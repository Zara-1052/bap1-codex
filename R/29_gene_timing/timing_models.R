# 29_gene_timing/timing_models.R
# The RNA model uses 24 libraries. The H3K27me3 comparison uses
# four nominal animal pairs per age. Keep their designs distinct.
source("29_sides/shared_contrasts.R")
gene_root <- "29_gene_timing/tables"
trap_groups <- c("P7_Math1","P7_Neurod1","P21_Neurod1")
rna_terms <- c("early_genotype","adult_genotype","genotype_age_interaction")
gene_age_input <- function() readRDS(file.path(gene_root,"gene_measurements.rds"))
# Genotype is compared within sex, age and litter/date groups.
# Include a separate adult increment and no additional intercept.
rna_design <- function(meta) {
  key <- paste(meta$age_days,meta$sex,meta$birth_date,meta$collection_date,sep="-")
  levels <- sort(unique(key),method="radix")
  indicators <- 1*outer(key,levels,"==")
  mutant <- as.integer(meta$condition=="mut")
  adult <- as.integer(meta$stage=="adult")
  x <- cbind(indicators,mutant,adult*mutant)
  dimnames(x) <- list(meta$accession,c(levels,"mutant","adult_mutant"))
  stopifnot(qr(x)$rank==ncol(x))
  x
}
rna_change <- function(values,design) {
  fit <- lm.fit(design,values)
  variance <- solve(crossprod(design))*sum(fit$residuals^2)/fit$df.residual
  index <- ncol(design)-1:0
  contrasts <- rbind(P11_P12=c(1,0),adult=c(1,1),adult_minus_early=c(0,1))
  estimate <- as.vector(contrasts%*%fit$coefficients[index])
  uncertainty <- sqrt(diag(contrasts%*%variance[index,index]%*%t(contrasts)))
  half <- qt(.975,fit$df.residual)*uncertainty
  stopifnot(abs(estimate[2L]-estimate[1L]-estimate[3L])<1e-12)
  data.table(age=rownames(contrasts),estimate,low=estimate-half,high=estimate+half,df=fit$df.residual)
}
# Preserve the original 3,000 chromosome draws for a given roster.
# Missing secondary values remove weight from the two arms separately.
gene_contrast <- function(v,w,boot) {
  use <- is.finite(v)
  weights <- w*use
  weights <- sweep(weights,2L,colSums(weights),"/")
  measurement <- v
  measurement[!use] <- 0
  samples <- boot(weights*measurement)/boot(weights)
  limits <- as.numeric(quantile(samples[,1L]-samples[,2L],c(.025,.975),type=7))
  data.table(upper=sum(weights[,1L]*measurement),lower=sum(weights[,2L]*measurement),
    estimate=sum((weights[,1L]-weights[,2L])*measurement),chr_low=limits[1L],chr_high=limits[2L])
}
