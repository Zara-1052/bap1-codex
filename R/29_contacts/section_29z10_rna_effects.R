# 29_contacts/section_29z10_rna_effects.R
# Do changes in the local adult RNA reads persist on unambiguous exons?
# Unit    a fragment category in one of seven genes and 14 adult RNA libraries
# Inputs  29z08 library identities and denominators, 29z09 fragment counts
# Outputs 29_contacts/tables/ zic_rna_effects.tsv, design matrix and normalized observations
# Working directory research/R
# Rscript 29_contacts/section_29z10_rna_effects.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_contacts/tables"
libraries <- fread(file.path(out,"zic_rna_libraries.tsv"))
counts <- fread(file.path(out,"zic_rna_counts.tsv"))
events <- setdiff(names(counts),c("sample","gene"))
scales <- c("size_factor","depth_sf")
min_mean <- 5
offset <- 0.5

# 29z10.1  Block the adult comparison by the five recorded strata ----
# There is one control and one mutant or two of each per stratum.
# Estimate a separate intercept for every age, sex and date group and
# a common mutant-minus-control change of log2(normalized count + 0.5).
design <- model.matrix(~0+stratum,libraries)
design <- cbind(design,genotype=as.integer(libraries$condition=="mut"))
stopifnot(qr(design)$rank==6L,nrow(design)==14L)
write_precise(cbind(data.table(sample=libraries$sample),as.data.table(design)),
              file.path(out,"zic_rna_design.tsv"))
control <- libraries$condition=="ctrl"
example <- counts[gene=="Zic1"][match(libraries$sample,sample)]
print(example[,.(sample,body,exon,clear_exon,annotated_splice)])
normalized <- example$clear_exon/libraries$size_factor
fit <- lm(log2(normalized+offset)~0+design)
print(summary(fit)$coefficients["designgenotype",])
print(confint(fit,"designgenotype"))
stopifnot(df.residual(fit)==8L)

# 29z10.2  Keep low-count categories visible without fitting a slope ----
# Report mean normalized counts and the number detected separately.
# Selection is based on the mean count before either normalization.
estimates <- observations <- list()
for (name in sort(unique(counts$gene),method="radix")) {
  x <- counts[gene==name]
  stopifnot(!anyDuplicated(x$sample),setequal(x$sample,libraries$sample))
  x <- x[match(libraries$sample,sample)]
  for (event in events) for (scale in scales) {
    raw <- x[[event]]
    y <- raw/libraries[[scale]]
    responsive <- mean(raw)>=min_mean
    key <- paste(name,event,scale)
    observations[[key]] <- data.table(gene=name,region=event,scale=scale,sample=x$sample,
                          count=raw,normalized=y,response=log2(y+offset),included=responsive)
    beta <- lower <- upper <- NA_real_
    if (responsive) {
      model <- lm(log2(y+offset)~0+design)
      ci <- confint(model,"designgenotype")
      beta <- unname(coef(model)["designgenotype"])
      lower <- ci[1,1]
      upper <- ci[1,2]
    }
    estimates[[key]] <- data.table(gene=name,region=event,scale=scale,raw_mean=mean(raw),
       ctrl_mean=mean(y[control]),mut_mean=mean(y[!control]),
       n_control_positive=sum(raw[control]>0),n_mut_positive=sum(raw[!control]>0),
       effect=beta,low=lower,high=upper)
  }
}
effects <- rbindlist(estimates)
print(effects[scale=="size_factor" & region %in% c("clear_exon","annotated_splice"),
              .(gene,region,raw_mean,n_control_positive,n_mut_positive,effect,low,high)])
write_precise(effects,file.path(out,"zic_rna_effects.tsv"))
write_precise(rbindlist(observations),file.path(out,"zic_rna_normalized.tsv.gz"))
cat(sprintf("Saved %d RNA slopes and %d low-count rows in %s\n",sum(!is.na(effects$effect)),
            sum(is.na(effects$effect)),out))
