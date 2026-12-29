# 48_inside_genes/section_48g_within_gene_DNA.R
# Does the block with a larger H3K36me2 response also gain more modified CG?
# Unit: a high-minus-low response inside a gene, then an average over genes.
# Inputs: 48e site measurements and 48f assignments of interior blocks.
# Outputs: 48_inside_genes/blocks/{effects.tsv,primary_pools.tsv,primary_per_gene.tsv.gz,
# block_eligibility.tsv.gz,primary_omissions.tsv,primary_gene_contributions.tsv.gz}
# Working directory: research/R
# Rscript 48_inside_genes/section_48g_within_gene_DNA.R

suppressPackageStartupMessages(library(dplyr))
source("48_inside_genes/block_contrasts.R")
out <- Sys.getenv("BAP1_BLOCK_OUTPUT","48_inside_genes/blocks")
blocks <- readRDS(file.path(out,"block_definitions.rds"))$blocks
scores <- readRDS(file.path(out,"block_weights.rds"))
measurements <- read_block_data(out)
pools <- dna_pools()
data.table::setDTthreads(1L)
primary <- "k36 sequence"
stopifnot(identical(scores$block,blocks$block))
chromosomes <- paste0("chr",1:19)

# 1. Start with every common CpG. Retain an expressed gene only when
# all its nominated blocks clear the artifact and 20-dyad screens.
# A block can take different roles in the 36 assignments.
x <- measurements$all
candidate <- scores$weights[[primary]]
eligibility <- block_eligibility(blocks,x,candidate,"clean")
print(table(eligibility$reason))
keep <- eligibility$keep
w <- normalize_blocks(candidate,keep)
print(head(data.frame(blocks[keep,c("id","name","ordinal")],w,n=x$n[keep])))
cat(length(unique(blocks$id[keep])),"genes,",sum(keep),"blocks and",sum(x$n[keep]),"dyads\n")

# 2. Trace Xkr4. Subtract adult control from mutant for each sex
# and batch. Then take the difference between the high and low sides.
# This weighted comparison is conditional on the chromatin assignment.
marks <- block_chemistry(x[keep, ])
adult_total <- rowMeans(marks$T[,13:16]-marks$T[,9:12])
gene <- blocks$name[keep]=="Xkr4"
if (!any(gene)) gene <- blocks$id[keep]==blocks$id[keep][1]
print(data.frame(name=blocks$name[keep][gene],block=x$block[keep][gene],adult_total=adult_total[gene],w[gene, ]))
within <- sum(adult_total[gene]*(w[gene,1]-w[gene,2]))/sum(w[gene,1])
cat("Within-gene total difference",within,"percentage points\n")

# 3. Keep both kinds of uncertainty. The genomic calculation leaves
# out a chromosome and renormalizes fixed weights. The biological
# calculation uses four observed pairs per age, combining independent
# variances for contrasts involving two ages.
summarize_blocks <- function(definition,data,weight,label,main=FALSE) {
  stopifnot(identical(definition$block,data$block),max(abs(colSums(weight)-1))<1e-10)
  marks <- block_chemistry(data)
  responses <- block_responses(marks)
  delta <- responses$means
  signed <- weight[,1]-weight[,2]
  average <- crossprod(weight,delta)
  effect <- average[1, ]-average[2, ]
  by_pool <- t(vapply(responses$by_pool,function(x) as.numeric(crossprod(signed,x)),numeric(4)))
  stopifnot(max(abs(rowMeans(by_pool)-effect))<1e-8)

  # Normalize within a gene before counting directions or quantiles.
  # One gene with a large weight still counts once in the distribution.
  mass <- rowsum(weight,definition$id)
  stopifnot(max(abs(mass[,1]-mass[,2]))<1e-10,min(mass)>0)
  contribution <- rowsum(signed*delta,definition$id)
  gene_effect <- contribution/mass[,1]
  stopifnot(max(abs(colSums(contribution)-effect))<1e-8)
  chr <- factor(definition$chrom,levels=chromosomes)
  stopifnot(!anyNA(chr))
  observed_mass <- rowsum(weight,chr)
  sums <- rowsum(signed*delta,chr)
  removed <- matrix(0,19L,ncol(delta),dimnames=list(chromosomes,colnames(delta)))
  removed[rownames(sums), ] <- sums
  omitted_mass <- numeric(19)
  omitted_mass[match(rownames(observed_mass),chromosomes)] <- observed_mass[,1]
  stopifnot(max(abs(observed_mass[,1]-observed_mass[,2]))<1e-9,max(omitted_mass)<1)
  omissions <- (rep(1,19) %o% effect-removed)/(1-omitted_mass)
  interval <- qt(.975,18)*sqrt(18/19*colSums(sweep(omissions,2,colMeans(omissions))^2))
  paired <- block_pool_intervals(by_pool)
  stage <- rep(age_terms,each=length(block_forms))
  form <- rep(block_forms,length(age_terms))
  quantiles <- apply(gene_effect,2,quantile,probs=c(.1,.5,.9),names=FALSE)
  result <- data.frame(label,genes=nrow(mass),blocks=nrow(data),
      effective_genes=1/sum(mass[,1]^2),n_dyads=sum(data$n),retained_mass=label$weight,stage,form,
      high=average[1, ],low=average[2, ],effect,chr_lo=effect-interval,chr_hi=effect+interval,
      pool_lo=effect-paired,pool_hi=effect+paired,gene_mean=colMeans(gene_effect),
      gene_median=quantiles[2, ],gene_p10=quantiles[1, ],gene_p90=quantiles[3, ],
      negative=colSums(gene_effect<0),positive=colSums(gene_effect>0),
      more_than_one=colSums(gene_effect>1),less_than_negative_one=colSums(gene_effect< -1),
      mass_positive=colSums(mass[,1]*(gene_effect>0)),mass_negative=colSums(mass[,1]*(gene_effect<0)),
      row.names=NULL)
  by_pool[!stage %in% c("P12","adult"), ] <- NA_real_
  result <- data.frame(result,female_1=by_pool[,1],female_2=by_pool[,2],
          male_1=by_pool[,3],male_2=by_pool[,4],first=rowMeans(by_pool[,c(1,3)]),
          second=rowMeans(by_pool[,c(2,4)]),row.names=NULL)

  if (main) {
    gene <- definition[match(rownames(mass),definition$id),c("id","name","chrom","strand","gene_bp")]
    write_precise(data.frame(gene,mass,gene_effect,row.names=NULL),file.path(out,"primary_per_gene.tsv.gz"))
    write_precise(data.frame(gene,contribution,row.names=NULL),file.path(out,"primary_gene_contributions.tsv.gz"))
    write_precise(data.frame(chrom=chromosomes,omitted_mass,omissions),file.path(out,"primary_omissions.tsv"))
    observed <- bind_rows(lapply(block_forms,function(f) {
      y <- crossprod(weight,marks[[f]])
      data.frame(offset=0:15,pools,feature=f,high=y[1, ],low=y[2, ],
                 difference=as.numeric(crossprod(signed,marks[[f]])),row.names=NULL)
    }))
    write_precise(observed,file.path(out,"primary_pools.tsv"))
  }
  result
}
primary_label <- data.frame(driver="k36",model="sequence",unit="all",rule="clean",weight=sum(candidate[keep,1]))
estimate <- summarize_blocks(blocks[keep, ],x[keep, ],w,primary_label,TRUE)
print(estimate %>% filter(stage=="adult") %>% select(form,high,low,effect,chr_lo,chr_hi,pool_lo,pool_hi,positive,negative))

# 4. Restrict the CpGs, change the weighting or change the nomination
# and matching scheme. The public coverage screens still measure Bap1
# effects. They do not substitute an external genotype contrast.
results <- audits <- list()
for (i in seq_len(nrow(scores$groups))) {
  definition <- scores$groups[i, ]
  key <- paste(definition$driver,definition$match)
  proposed <- scores$weights[[key]]
  units <- if (key==primary) c("all","depth5","visible","pooled","P39","tissues") else "all"
  for (unit in units) {
    rules <- if (key==primary && unit=="all") c("clean","covered","nonempty","ample") else "clean"
    values <- measurements[[unit]]
    for (rule in rules) {
      eligible <- block_eligibility(blocks,values,proposed,rule)
      use <- eligible$keep
      label <- data.frame(driver=definition$driver,model=definition$match,unit,rule,
                        weight=sum(proposed[use,1]))
      tag <- paste(key,unit,rule)
      audits[[tag]] <- data.frame(label,eligible,row.names=NULL)
      if (key==primary && unit=="all" && rule=="clean") results[[tag]] <- estimate else
         results[[tag]] <- summarize_blocks(blocks[use, ],values[use, ],normalize_blocks(proposed,use),label)
    }
  }
}
effects <- bind_rows(results)
print(effects %>% filter(stage=="adult",form=="T") %>%
    select(driver,model,unit,rule,genes,weight,effect,chr_lo,chr_hi))
write_precise(effects,file.path(out,"effects.tsv"))
write_precise(bind_rows(audits),file.path(out,"block_eligibility.tsv.gz"))
cat(nrow(effects),"effects in",out,"\n")
