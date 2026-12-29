# 97_rna_discussion/section_97r01_long_gene_contrast.R
# Can long genes differ in RNA and DNA despite a similar H2AK119ub response?
# Unit    One gene within each assay, then one weighted library contrast.
# Inputs  19e 100 kb eligibility and profiles, 19f independent-covariate weights.
# Outputs 97_rna_discussion/tables/long_{genes,balance,libraries,contrasts}.tsv.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r01_long_gene_contrast.R

source("shared/precision.R")
source("19_long_genes/matching.R")
input <- "19_long_genes/tables"
out <- "97_rna_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genes <- readRDS(file.path(input,"lab100_genes_unrounded.rds"))
profiles <- readRDS(file.path(input,"lab100_profiles.rds"))
weights <- readRDS(file.path(input,"lab100_weights_unrounded.rds"))
readouts <- c(ub="H2AK119ub",ac="H3K27ac",exons="Nuclear RNA",
              mc="5mCG",hmc="5hmCG",total="5mCG + 5hmCG")
min_length <- 100000L
stopifnot(identical(genes$gid,weights$gid),!anyDuplicated(genes$gid))

# 1. Keep the Brd4-only and Etv1-only loss groups separate from the
# shared and opposite-direction lists. A gene outside a published list
# has unknown response there. 19e defines common assay eligibility.
frame <- genes[c("gid","name","chrom","length","biotype","expressed","full_support","measured",
                 "main","changed_parent","brd4_loss","etv1_loss","etv1_gain","panel")]
frame$complete_reference <- complete.cases(genes[external_terms])
eligible <- frame$main & frame$complete_reference & frame$length>=min_length
brd <- with(frame,eligible & brd4_loss & !etv1_loss & !etv1_gain)
etv <- with(frame,eligible & etv1_loss & !brd4_loss)
print(table(frame$main,frame$panel))
excluded <- frame[(frame$brd4_loss | frame$etv1_loss) & !brd & !etv,]
print(head(excluded))
weight <- weights$external
stopifnot(all(brd==(weight>0)),all(etv==(weight<0)),all(frame$main==
          (frame$expressed & frame$measured & frame$full_support)))
positive <- pmax(weight,0)
negative <- -pmin(weight,0)
stopifnot(abs(sum(positive)-1)<1e-12,abs(sum(negative)-1)<1e-12)
frame$weight <- weight
support <- weight_support(weight)
print(support)
write_precise(frame,file.path(out,"long_genes.tsv"))

# 2. Equal weighted means of 14 external features do not guarantee
# identical distributions. Effective count is the reciprocal squared
# weight sum in each arm. No mutant outcome enters that balance.
balance <- do.call(rbind,lapply(external_terms,function(key) {
  x <- as.numeric(genes[[key]])
  first <- sum(x[brd]*positive[brd])
  second <- sum(x[etv]*negative[etv])
  pooled <- x[brd | etv]
  spread <- sqrt(mean((pooled-mean(pooled))^2))
  data.frame(covariate=key,Brd4=first,Etv1=second,std_difference=(first-second)/spread)
}))
print(balance)
stopifnot(max(abs(balance$std_difference))<1e-6)
write_precise(balance,file.path(out,"long_balance.tsv"))

# 3. Each library contributes the Brd4-minus-Etv1 weighted difference.
# Compare that difference between mutants and controls. For nuclear RNA
# 19e used log2(normalized counts + 0.5), with an intercept per adult age.
rna <- profiles$adult_exons
brd_score <- drop(crossprod(positive[brd],rna$x[brd,]))
etv_score <- drop(crossprod(negative[etv],rna$x[etv,]))
difference <- brd_score-etv_score
print(data.frame(sample=rna$labels,mutant=rna$mutant,brd_score,etv_score,difference))
print(estimate_score(rna,difference))

# 4. The biological-library interval holds the genes and weights fixed.
# DNA uses four sex-by-batch intercepts. For chromatin, the recorded
# design has one intercept, so its two sample variances enter separately.
libraries <- estimates <- list()
for (key in names(readouts)) {
  a <- profiles[[paste0("adult_",key)]]
  stopifnot(all(a$valid[brd | etv]),nrow(a$x)==nrow(frame))
  left <- weighted_score(a,positive)
  right <- weighted_score(a,negative)
  score <- left-right
  estimate <- estimate_score(a,score)
  libraries[[key]] <- data.frame(metric=key,sample=a$labels,genotype=as.integer(a$mutant),
                                 group1=left,group0=right,contrast=score,row.names=NULL)
  estimates[[key]] <- data.frame(metric=key,readout=readouts[[key]],units=a$units,
     adjustment=if (ncol(a$design)==2L) "Welch" else if (key=="exons") "age" else "sex by batch",
     estimate,support,n_features=length(external_terms),row.names=NULL)
}
summary <- do.call(rbind,estimates)
print(summary[c("readout","units","n_ctrl","n_mut","estimate","lo","hi")])
# In this analysis the displayed sum contains classified M and H only.
# Its interval comes from summing within each library before fitting.
stopifnot(identical(libraries$mc$sample,libraries$hmc$sample),
          identical(libraries$mc$sample,libraries$total$sample),
          max(abs(libraries$total$contrast-libraries$mc$contrast-libraries$hmc$contrast))<1e-10)
write_precise(do.call(rbind,libraries),file.path(out,"long_libraries.tsv"))
write_precise(summary,file.path(out,"long_contrasts.tsv"))
cat("Saved six measurements for",sum(brd),"Brd4-only and",sum(etv),"Etv1-only genes in",out,"\n")
