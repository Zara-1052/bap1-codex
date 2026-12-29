# 49_four_dna/section_49f_expression.R
# How much RNA difference remains in the held-out libraries after balancing?
# Unit: a weighted RNA difference per library and per matched gene population.
# Inputs: 49b expression values and membership, 49c weights and 49e marker checks.
# Outputs: 49_four_dna/tables/{rna.tsv,rna_designs.rds}
# Working directory: research/R
# Rscript 49_four_dna/section_49f_expression.R

suppressPackageStartupMessages(library(dplyr))
source("49_four_dna/paired_profiles.R")
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
scores <- readRDS(file.path(tables,"gene_expression.rds"))
markers <- read.delim(file.path(tables,"markers.tsv"),na.strings="NA")
gene_panel <- read_population("genes")
indices <- c(scores$testing,scores$testing+7L)
samples <- as.data.frame(scores$samples)[indices, ]
data.table::setDTthreads(1L)

# 1. Reconstruct three nuisance strata from actual RNA sample metadata.
# Replicates 6 and 7 occupy the same cell. The residual df is four.
cells <- interaction(samples$age_days,samples$sex,samples$birth_date,samples$collection_date,drop=TRUE)
design <- cbind(model.matrix(~0+cells),mutant=as.integer(samples$condition=="mut"))
rownames(design) <- samples$public_name
print(design)
stopifnot(nlevels(cells)==3L,qr(design)$rank==4L,
          all(outer(cells,cells,"==")==outer(rep(c(1,2,3,3),2),rep(c(1,2,3,3),2),"==")))

# 2. For each method, average the two training weight vectors before
# renormalizing each arm. Use only the eight held-out RNA libraries.
estimates <- fits <- list()
for (case in c("genes","remote","body")) {
  group <- read_population(case)
  sites <- group$sites
  j <- match(sites$id10,scores$genes)
  stopifnot(!anyNA(j),all(scores$genes[j]==sites$id10))
  y <- scores$values[j,indices]
  methods <- c("frozen",setdiff(models_by_question[[case]],"original"))
  for (model in methods) {
    method <- model
    mass <- test_weights(case,method,sites)
    mean_w <- (mass[[1]]+mass[[2]])/2
    weighted <- genomic_weights(mean_w,sites$chrom)
    values <- array(crossprod(weighted,y),c(20L,4L,8L))
    changes <- lapply(1:20,function(i) {
      scores <- contrasts49%*%values[i,, ]
      scores[,5:8]-scores[,1:4]
    })
    means <- t(vapply(changes,rowMeans,numeric(nrow(contrasts49))))
    interval <- genomic_interval(means)
    response <- t(contrasts49%*%values[1,, ])
    fit <- lm.fit(design,response)
    se <- sqrt(colSums(fit$residuals^2)/fit$df.residual*solve(crossprod(design))[4,4])
    half <- qt(.975,fit$df.residual)*se
    stopifnot(max(abs(fit$coefficients[4, ]-interval$value))<1e-10)
    pairs <- setNames(as.data.frame(changes[[1]]),c("r3","r5","r6","r7"))
    tag <- paste(case,method)
    fits[[tag]] <- list(design=design,samples=samples,weighted_expression=response,
                        coefficients=fit$coefficients,df=fit$df.residual)
    estimates[[tag]] <- data.frame(analysis=case,method,sites=nrow(sites),
           typed=sum(typed_support(group$dna)),contrast=rownames(contrasts49),
           estimate=interval$value,chr_lo=interval$lo,chr_hi=interval$hi,
           lib_lo=interval$value-half,lib_hi=interval$value+half,pairs,row.names=NULL)
  }
}
results <- bind_rows(estimates)
paired <- inner_join(results,markers,by=c("analysis","method","contrast"),relationship="one-to-one")
stopifnot(max(abs(paired$estimate-paired$held_rna))<1e-8)
print(filter(results,analysis=="remote",contrast=="discordant") %>%
       select(method,sites,estimate,chr_lo,chr_hi,lib_lo,lib_hi))
write_precise(results,file.path(tables,"rna.tsv"))
saveRDS(fits,file.path(tables,"rna_designs.rds"))
cat("Saved weighted outcomes and library designs in",tables,"\n")
