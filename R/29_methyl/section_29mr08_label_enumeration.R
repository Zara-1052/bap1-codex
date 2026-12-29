# 29_methyl/section_29mr08_label_enumeration.R
# How unusual are the fixed-weight contrasts among genotype labelings with the observed sex and date balance?
# Unit    one of 24 valid genotype assignments for eight biological libraries
# Inputs  29mr07 eligibility and scores, 29mr04 pooled effects, 29mr03 contrast matrix
# Outputs 29_methyl/tables/ methyl_validation.tsv, all labelings and the individual null contrasts
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr08_label_enumeration.R

library(data.table)
setDTthreads(1L)
source("29_methyl/outcomes.R")
out <- methyl_root
populations <- c("main","genes")
selections <- c("all","unique_bin","equal_bins","disjoint")
tie <- 1e-9

# 29mr08.1  Enumerate all mutant subsets within the recorded strata ----
# Preserve each stratum's count and give each genotype four
# observations. The sign reversal of any assignment must be in
# the same reference set. This is a fixed-weight sensitivity.
genotype_labels <- function(meta) {
  groups <- split(seq_len(nrow(meta)),meta$collection)
  possibilities <- lapply(groups,function(ids) {
    n <- sum(meta$condition[ids]=="mut")
    stopifnot(2L*n==length(ids))
    combn(ids,n,simplify=FALSE)
  })
  grid <- expand.grid(lapply(possibilities,seq_along))
  signs <- matrix(-.25,nrow(grid),nrow(meta),dimnames=list(NULL,meta$sample))
  for (i in seq_len(nrow(grid))) for (j in seq_along(possibilities)) {
    mutants <- possibilities[[j]][[grid[i,j]]]
    signs[i,mutants] <- .25
  }
  stopifnot(nrow(signs)==24L,!anyDuplicated(signs,MARGIN=1L),all(rowSums(signs)==0),
       all(colSums(signs)==0),all(vapply(groups,function(j)all(rowSums(signs[,j,drop=FALSE])==0),TRUE)))
  signs
}
example <- readRDS(file.path(out,"assays_main.rds"))
print(genotype_labels(example$observed$adult$meta)[1:3,])

# 29mr08.2  Use the 29mr07 count tables to fit each contrast anew ----
# The bin and overlap alternatives multiply existing arm masses
# before normalization. They do not select new matched controls.
assess_labels <- function(w,measurement,scale,info,expected) {
  arm <- crossprod(w,measurement)
  if (scale=="ratio") arm <- log2(arm)
  all <- four_comparisons%*%arm
  signs <- genotype_labels(info)
  permutation <- signs%*%t(all)
  result <- list()
  info <- copy(info)
  info[,mutant:=as.integer(condition=="mut")]
  for (label in rownames(all)) {
    y <- as.numeric(all[label,])
    fit <- lm(y~factor(collection)+mutant,data=info)
    beta <- unname(coef(fit)["mutant"])
    ci <- confint(fit,"mutant")
    prior <- expected[contrast==label,estimate]
    stopifnot(length(prior)==1L,abs(beta-mean(y[5:8]-y[1:4]))<1e-10)
    null <- permutation[,label]
    counts <- data.table(permutations=length(null),absolute_at_least=sum(abs(null)>=abs(beta)-tie),
                       less_equal=sum(null<=beta+tie),greater_equal=sum(null>=beta-tie))
    result[[label]] <- cbind(contrast=label,estimate=beta,low=ci[1L],high=ci[2L],
                              deviation=abs(beta-prior),counts)
  }
  list(main=rbindlist(result),signs=signs,distribution=permutation)
}

# 29mr08.3  Repeat on each response scale and population ----
tests <- null <- design <- list()
for (population in populations) {
  source <- readRDS(file.path(out,paste0("assays_",population,".rds")))
  previous <- fread(file.path(out,paste0("methyl_disjoint_",population,"_effects.tsv")),dec=".")
  w0 <- arm_weights(source$key,source$key$landmark)
  rules <- if (population=="genes") "all" else selections
  for (assay in names(source$observed)) {
    p <- source$observed[[assay]]
    modes <- if (is.null(p$rate)) "meanlog" else c("ratio","meanlog")
    for (metric in modes) for (scenario in rules) {
      use <- source$key[[scenario]]
      mass <- w0*use
      stopifnot(min(colSums(mass))>0)
      w <- sweep(mass,2L,colSums(mass),"/")
      y <- if (metric=="ratio") p$rate else p$meanlog
      target <- previous[outcome==assay & scale==metric & mode!="unique"]
      check <- assess_labels(w,y,metric,p$meta,target)
      if (scenario=="all") stopifnot(max(check$main$deviation)<1e-8)
      stamp <- data.table(population,measurement=assay,scale=metric,selection=scenario,n=sum(use>0))
      tests[[length(tests)+1L]] <- cbind(stamp,check$main)
      null[[length(null)+1L]] <- cbind(stamp,assignment=1:24,as.data.table(check$distribution))
      design[[paste(population,assay)]] <- check$signs
    }
  }
}
results <- rbindlist(tests)
print(results[selection=="all",.(effects=.N,max_diff=max(deviation)),by=population])
print(results[selection=="all" & contrast %in% c("K_average","M_average") & scale=="meanlog",
              .(population,measurement,contrast,estimate,absolute_at_least)])
write_precise(results,file.path(out,"methyl_validation.tsv"))
write_precise(rbindlist(null),file.path(out,"valid_label_effects.tsv.gz"))
saveRDS(design,file.path(out,"valid_label_sets.rds"))
cat("Saved",nrow(results),"fixed-weight label comparisons in",out,"\n")
