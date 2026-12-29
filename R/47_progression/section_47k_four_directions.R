# 47_progression/section_47k_four_directions.R
# Could all four directional changes be distinguished from noise at
# a single gene? Unit: one coding body and four pools per group.
# Inputs: 47d pooled DNA percentages. Outputs: 47_progression/tables/
# gene_conjunctions.tsv.gz, gene_conjunction_counts.tsv, zero_errors.tsv
# and conjunction_designs.rds. Working directory: research/R
# Rscript 47_progression/section_47k_four_directions.R

suppressPackageStartupMessages(library(dplyr))
source("47_progression/measurements.R")
source("shared/precision.R")
tables <- "47_progression/tables"
pools <- read.delim(file.path(tables,"pools.tsv"))
coding <- readRDS("47_progression/measurements/genes.rds")
signs <- list(switch=c(-1,1,1,-1),reverse=c(1,-1,-1,1),
              stable_A=c(1,-1,1,-1),stable_B=c(-1,1,-1,1))
thresholds <- c(0,.5,1,2)
terms <- c("P12_mc","P12_hmc","adult_mc","adult_hmc")
mc <- get_dna(coding,"genes","mc")
hmc <- get_dna(coding,"genes","hmc")
stopifnot(identical(mc$regions,hmc$regions))
effects <- mc$regions[c("id","name","chrom","start","end","ncg")]

# 1. A gene's sample size comes from the pools. Adjust for sex at
# each age and the second batch in adults. Keep separate residual
# variances for every gene, stage and modification.
designs <- list()
for (stage in c("P12","adult")) {
  i <- which(pools$stage==stage)
  design <- cbind(intercept=1,mutant=as.integer(pools$condition[i]=="mutant"),
                  male=as.integer(pools$sex[i]=="male"))
  if (stage=="adult") design <- cbind(design,batch2=as.integer(pools$batch[i]==2))
  rownames(design) <- pools$sample_id[i]
  print(design)
  designs[[stage]] <- design
  weights <- solve(crossprod(design),t(design))
  df <- nrow(design)-ncol(design)
  for (mark in c("mc","hmc")) {
    x <- if (mark=="mc") mc$value else hmc$value
    values <- t(x[,i])
    beta <- weights %*% values
    residual <- values-design %*% beta
    estimate <- beta["mutant",]
    se <- sqrt(colSums(residual^2)/df*sum(weights["mutant",]^2))
    stopifnot(max(abs(estimate-colMeans(values[5:8,])+colMeans(values[1:4,])))<1e-8)
    key <- paste(stage,mark,sep="_")
    effects[[key]] <- estimate
    effects[[paste0(key,"_se")]] <- se
    effects[[paste0(key,"_df")]] <- df
  }
}
saveRDS(designs,file.path(tables,"conjunction_designs.rds"))

# 2. The first historical run stopped here on rows with zero standard
# error. Each also has zero effect. Such a row supplies no evidence for
# that direction and stays in the multiple-testing family.
q <- as.matrix(effects[terms])
se <- as.matrix(effects[paste0(terms,"_se")])
df <- as.matrix(effects[paste0(terms,"_df")])
print(colSums(se==0))
stopifnot(all(is.finite(se)),all(se>=0),all(abs(q[se==0])<1e-10))
effects$any_zero_error <- rowSums(se==0)>0
write_precise(filter(effects,any_zero_error),file.path(tables,"zero_errors.tsv"))

# 3. The least convincing of four one-sided tests determines the
# conjunction p-value. Adjust over all genes separately for each
# direction pattern and required minimum effect in percentage points.
rows <- list()
for (threshold in thresholds) for (event in names(signs)) {
  aligned <- sweep(q,2,signs[[event]],"*")
  p <- matrix(1,nrow(q),ncol(q))
  valid <- se>0
  statistic <- (aligned[valid]-threshold)/se[valid]
  p[valid] <- pt(statistic,df[valid],lower.tail=FALSE)
  largest <- pmax(p[,1],p[,2],p[,3],p[,4])
  bh <- p.adjust(largest,method="BH")
  label <- paste(event,sprintf("%.1f",threshold),sep="_")
  effects[[paste0(label,"_p")]] <- largest
  effects[[paste0(label,"_q")]] <- bh
  rows[[label]] <- data.frame(threshold,model="stage_t",event,n=nrow(q),
    point=sum(rowSums(aligned>threshold)==4),p10=sum(largest<.1),p05=sum(largest<.05),
    BH05=sum(bh<.05),smallest=min(largest),minimum_q=min(bh))
}
summary <- bind_rows(rows)
print(summary)
write_precise(summary,file.path(tables,"gene_conjunction_counts.tsv"))
saveRDS(effects,file.path(tables,"gene_conjunctions.rds"))
write_precise(effects,file.path(tables,"gene_conjunctions.tsv.gz"),8)
cat("All four effects and their simultaneous evidence in",tables,"\n")
