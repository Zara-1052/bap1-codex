# 68_rank/section_68nr06_fold_assignments.R
# Is the rank departure sensitive to the order of the five chromosome folds?
# Unit: one direct determinant comparison per mouse, split, class and fold rule.
# Inputs: 68nr01 sums and 68nr03 primary results.
# Outputs: tables/validate_rank.tsv, alternative_folds.tsv and role_orders.tsv.
# Working directory: research/R
# Rscript 68_rank/section_68nr06_fold_assignments.R

suppressPackageStartupMessages(library(dplyr))
source("68_rank/affine_restriction.R")
profile <- read_preferences()
seed <- 373154L
np <- reticulate::import("numpy",convert=FALSE)
generator <- np$random$default_rng(seed)
permuted <- function() as.integer(reticulate::py_to_r(generator$permutation(fold_sets)))
partitions <- list(original=fold_sets,random1=permuted(),random2=permuted())
permutations <- as.matrix(expand.grid(rep(list(1:5),5))[,5:1])
permutations <- permutations[apply(permutations,1,anyDuplicated)==0L,]
colnames(permutations) <- colnames(rotations)
stopifnot(nrow(permutations)==120L)
write_precise(data.frame(chrom=autosomes,as.data.frame(partitions)),file.path(rank_tables,"alternative_folds.tsv"))
write_precise(as.data.frame(permutations),file.path(rank_tables,"role_orders.tsv"))

# 1. This time take the full determinant of each populated matrix
# directly. NumPy provides a batched determinant just as R's det()
# supplies the individual calculation. The observations, weights,
# contrasts and denominator are all assembled below.
determinants <- function(x) {
  z <- as.numeric(reticulate::py_to_r(np$linalg$det(x)))
  probe <- seq(1,nrow(x),by=1024)
  direct <- vapply(probe,function(i) det(x[i,,]),0)
  stopifnot(max(abs(direct-z[probe]))<1e-12)
  z
}
calculate <- function(sums,word,direction,orders,minimum) {
  n <- lapply(sums,function(a) a[,word,1])
  means <- lapply(seq_along(n),function(i)
    sweep(sums[[i]][,word,2:5],c(1,2),replace(n[[i]],n[[i]]==0L,1),"/"))
  # Keep the full Cartesian order of role then word for each row.
  pick <- function(role,group,counts=FALSE) {
    by_fold <- if (counts) n else means
    do.call(rbind,lapply(orders[,role],function(i) {
       if (counts) matrix(by_fold[[i]][group,],ncol=1) else by_fold[[i]][group,,]
    }))
  }
  valid <- Reduce("&",lapply(1:4,function(j) pick(j,j,TRUE)>=minimum))[,1]
  quiet <- pick(1,1)
  contrast <- array(0,c(nrow(quiet),4,4))
  for (j in 1:3) contrast[,j,] <- pick(j+1L,j+1L)-quiet
  den <- determinants(contrast[,1:3,1:3,drop=FALSE])
  do.call(rbind,lapply(1:4,function(k) {
    gain <- 3L+2L*k
    loss <- gain+1L
    weight <- as.vector(pmin(pick(5,gain,TRUE),pick(5,loss,TRUE)))*valid
    contrast[,4,] <- pick(5,gain)-pick(5,loss)
    top <- determinants(contrast)
    num <- sum(weight*rep(direction,nrow(orders))*top)
    base <- sum(weight*den)
    stopifnot(num>0,base>0)
    data.frame(split=age_screens[k],mass=sum(weight)/nrow(orders),
      contexts=sum(rowSums(matrix(weight,nrow=length(word)))>0),
      numerator=num/sum(weight),denominator=base/sum(weight),residual=100*num/base)
  }))
}

# 2. Use only the all-reported denominator at the primary depth.
# Redraw the fold membership twice, keeping each chromosome intact.
# The second minimum increases reference support in *every* fold.
data <- lapply(autosomes,function(chr) readRDS(rank_file(chr))[,1,,,1:5])
scores <- profile$profiles["forward",,]-profile$profiles["reverse",,]
a <- scores[,"A"]
t <- scores[,"TM"]
comparisons <- list()
for (rule in names(partitions)) for (j in 1:2) {
  sums <- pool_folds(lapply(data,function(x) x[j,,,]),partitions[[rule]])
  for (group in c("both","opposed")) {
    direction <- if (group=="both") 1 else -1
    word <- which(abs(a)>=1 & sign(a)*t*direction>=.5)
    tests <- list(list(permutations,5L),list(permutations,20L))
    if (rule=="original") tests[[3]] <- list(rotations,5L)
    for (test in tests) {
      result <- calculate(sums,word,sign(a[word]),test[[1]],test[[2]])
      comparisons[[length(comparisons)+1L]] <- data.frame(folds=rule,sample=mouse_ids[j],group,
                  minimum=test[[2]],n_orders=nrow(test[[1]]),result)
    }
  }
  cat(rule,mouse_ids[j],"complete\n")
}
results <- bind_rows(comparisons)

# 3. Direct 4 by 4 determinants and the primary cofactor expansion
# should give identical ratios under the original ten rotations.
prior <- data.table::fread(file.path(rank_tables,"rank_omissions.tsv.gz"),data.table=FALSE,
                       colClasses=c(split="character")) %>%
  filter(threshold==5,omit==0,base=="reported") %>% select(sample,group,split,numerator,denominator,residual)
comparison <- results %>% filter(n_orders==10) %>% left_join(prior,by=c("sample","group","split"),
        relationship="one-to-one",suffix=c("_direct","_cofactor"))
for (name in c("numerator","denominator","residual")) {
  delta <- comparison[[paste0(name,"_direct")]]-comparison[[paste0(name,"_cofactor")]]
  stopifnot(max(abs(delta))<1e-9)
}
print(results %>% group_by(group,folds,minimum,n_orders) %>%
    summarise(across(c(mass,contexts,residual),mean),.groups="drop"))
write_precise(results,file.path(rank_tables,"validate_rank.tsv"))
cat("Saved",nrow(results),"independent fold checks in",rank_tables,"\n")
