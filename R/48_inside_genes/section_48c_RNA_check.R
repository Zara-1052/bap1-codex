# 48_inside_genes/section_48c_RNA_check.R
# Does the four-group comparison recover the independent nuclear RNA response?
# Unit: a weighted signal per library over the one-summit-per-gene set.
# Inputs: 48a genes and weights, 10 RNA normalized counts and sample identities.
# Outputs: 48_inside_genes/tables/four_rna_{check.tsv,designs.rds,genes.tsv}
# Working directory: research/R
# Rscript 48_inside_genes/section_48c_RNA_check.R

source("48_inside_genes/four_contrasts.R")
source("shared/precision.R")
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
rna <- Sys.getenv("BAP1_FOUR_RNA","10_rna/tables")
data.table::setDTthreads(1L)
roster <- readRDS(file.path(tables,"four_genes.rds"))
genes <- roster$genes
samples <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
counts <- data.table::fread(file.path(rna,"salmon_joint_unadjusted_normalized_counts.tsv"),
                            data.table=FALSE)
reserved <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=4),c(3,5,6,7))
samples$held <- samples$public_name %in% reserved
stopifnot(sum(samples$held)==8L,all(samples$stage[samples$held]=="adult"),
          setequal(samples$accession,names(counts)[-1]),!anyDuplicated(samples$public_name),
          !anyDuplicated(counts$gene_id))

# 1. Align by vM10 transcriptome gene ID. Apply the pseudocount before
# averaging across genes. Keep every gene's contribution to the focal contrast.
i <- match(genes$id10,counts$gene_id)
if (anyNA(i)) {print(genes[is.na(i),c("landmark","id10","gene")]);stop("Missing RNA gene")}
raw <- as.matrix(counts[i,samples$accession])
score <- log2(raw+.5)
weights <- as.matrix(genes[four_arms])%*%t(four_tests)
signal <- crossprod(weights,score)
individual <- crossprod(weights,as.matrix(roster$timing[c("log2_early_genotype","log2_adult_genotype")]))
contributions <- data.frame(genes[c("gene","id10","landmark")],weight=weights[,focal],
         baseline=score[,1],weighted=score[,1]*weights[,focal])
print(head(contributions[order(-abs(contributions$weighted)), ]))
write_precise(contributions,file.path(tables,"four_rna_genes.tsv"))

# 2. A joint age, sex, birth and collection date cell receives its own
# intercept. Fit mutant minus control at each age. Repeat with the adult
# libraries that were withheld from matching and then with the full set.
fit_age <- function(take) {
  meta <- samples[take, ]
  batch <- interaction(meta$age_days,meta$sex,meta$birth_date,meta$collection_date,drop=TRUE)
  design <- cbind(model.matrix(~0+batch),mutant=as.integer(meta$condition=="mut"))
  outcome <- t(signal[,take])
  fit <- lm.fit(design,outcome)
  stopifnot(fit$rank==ncol(design),all(is.finite(outcome)))
  df <- fit$df.residual
  variance <- colSums(fit$residuals^2)/df*solve(crossprod(design))[ncol(design),ncol(design)]
  list(samples=meta,design=design,outcome=outcome,
       estimate=fit$coefficients[ncol(design), ],variance=variance,df=df)
}
results <- fits <- list()
for (choice in c("held_adult","all")) {
  early <- fit_age(samples$stage=="p12")
  adult <- fit_age(samples$stage=="adult" & (choice=="all" | samples$held))
  fits[[choice]] <- list(early=early,adult=adult)
  # Independent ages require adding variances. No repeated-mouse
  # interpretation follows from the ordering of the libraries.
  v <- early$variance+adult$variance
  df <- v^2/(early$variance^2/early$df+adult$variance^2/adult$df)
  change <- list(estimate=adult$estimate-early$estimate,variance=v,df=df)
  estimates <- list(P11_P12=early,adult=adult,adult_minus_early=change)
  reference <- cbind(individual,individual[,2]-individual[,1])
  for (k in 1:3) {
    fit <- estimates[[k]]
    half <- qt(.975,fit$df)*sqrt(fit$variance)
    results[[length(results)+1L]] <- data.frame(contrast=rownames(four_tests),roster=choice,
        age=names(estimates)[k],value=fit$estimate,lo=fit$estimate-half,hi=fit$estimate+half,
        df=fit$df,joint=reference[,k],row.names=NULL)
  }
}
check <- do.call(rbind,results)
print(check[check$contrast==focal, ])
saveRDS(fits,file.path(tables,"four_rna_designs.rds"))
write_precise(check,file.path(tables,"four_rna_check.tsv"))
cat("Saved library-level fits and individual-gene comparison in",tables,"\n")
