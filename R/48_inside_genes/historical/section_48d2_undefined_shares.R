# 48_inside_genes/historical/section_48d2_undefined_shares.R
# Why did the first comparison of 5hmCG shares stop? Does the order of
# excluding unsupported windows and averaging assignment weights matter?
# Unit is a 4,001 bp window, one tissue pool and one histone assignment.
# Inputs are 48a–b windows, 29l2 assignments and the 01a pool order.
# Outputs are historical/undefined.tsv, retained_mass.tsv, split_shares.tsv
# and share_order.tsv. The earlier run did not produce a share estimate.
# Working directory is research/R.
# Rscript 48_inside_genes/historical/section_48d2_undefined_shares.R

suppressPackageStartupMessages(library(dplyr))
source("48_inside_genes/four_contrasts.R")
source("shared/precision.R")
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
weights_dir <- Sys.getenv("BAP1_FOUR_GROUPS","29_polycomb/tables/four_groups/retained")
out <- Sys.getenv("BAP1_SHARE_ORDER","48_inside_genes/historical")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
pools <- read.delim("01_measurements/tables/evoc_samples.tsv")
roster <- readRDS(file.path(tables,"four_genes.rds"))
windows <- readRDS(file.path(tables,"four_dna.rds")) %>% filter(scope=="window")
programs <- c("main","genes","control_A","control_B")
example <- "ub_4979"

# 1. A CpG can be observed and have no calls assigned to M or H. The
# previous guard required a share in every pool of every window. Find
# each failure, including the library that makes the ratio undefined.
stopifnot(!anyDuplicated(windows$landmark),all(windows$n>0),
          setequal(roster$main$landmark,windows$landmark),nrow(pools)==16L,
          identical(pools$stage,rep(c("P12","adult"),each=8)),
          identical(pools$condition,rep(rep(c("control","mutant"),each=4),2)))
m <- as.matrix(windows[paste0("M",0:15)])
h <- as.matrix(windows[paste0("H",0:15)])
denominator <- m+h
has_share <- rowSums(denominator>0)==ncol(denominator)
missing <- which(denominator==0,arr.ind=TRUE)
centers <- roster$main %>% select(landmark,chrom,center)
undefined <- data.frame(landmark=windows$landmark[missing[,1]],n_cpg=windows$n[missing[,1]],
                        sample=pools$sample_id[missing[,2]],M=m[missing],H=h[missing]) %>%
    left_join(centers,by="landmark",relationship="many-to-one")
print(filter(undefined,landmark==example))
cat("Earlier requirement that all shares exist",all(has_share),"\n")
cat(nrow(undefined),"undefined cells in",sum(!has_share),"of",length(has_share),"windows\n")
write_precise(undefined,file.path(out,"undefined.tsv"))

# 2. Derive a share on complete windows. Retain the full roster in the
# weight tables so an unsupported window can have zero or positive mass.
# Check the eight H3K27me1 splits against the pooled set of 288 assignments.
shares <- 100*h[has_share,,drop=FALSE]/denominator[has_share,,drop=FALSE]
keys <- windows$landmark[has_share]
read_splits <- function(program) {
  path <- file.path(weights_dir,paste0("methyl_disjoint_",program,"_weights.tsv.gz"))
  w <- data.table::fread(path,data.table=FALSE)
  stopifnot(!anyDuplicated(w[c("split","landmark")]),setequal(w$split,-1:7))
  expected <- if(program=="genes") roster$genes$landmark else roster$main$landmark
  stopifnot(all(w$used==ifelse(w$split==-1L,288,36)))
  matrices <- lapply(split(w,w$split),function(part) {
    stopifnot(setequal(part$landmark,expected))
    value <- as.matrix(part[match(expected,part$landmark),four_arms])
    stopifnot(all(value>=0),all(abs(colSums(value)-1)<1e-9))
    rownames(value) <- expected
    value
  })
  average <- Reduce("+",matrices[as.character(0:7)])/8
  stopifnot(max(abs(average-matrices[["-1"]]))<1e-12)
  matrices
}
main <- read_splits("main")
print(main[["-1"]][!rownames(main[["-1"]]) %in% keys,,drop=FALSE])

# 3. First take a weighted mean of H/(M+H) within each tissue pool.
# Compare mutant minus control in percentage points. Use separate groups
# of four pools at each age. The interaction subtracts P12 from adult.
pool_weights <- rbind(P12=c(rep(c(-.25,.25),each=4),rep(0,8)),
                      adult=c(rep(0,8),rep(c(-.25,.25),each=4)))
pool_weights <- rbind(pool_weights,interaction=pool_weights["adult",]-pool_weights["P12",])
estimate <- function(w) {
  support <- rownames(w) %in% keys
  present <- w[support,,drop=FALSE]
  mass <- colSums(present)
  aligned <- shares[match(rownames(present),keys),,drop=FALSE]
  stopifnot(all(mass>0),!anyNA(aligned))
  levels <- crossprod(sweep(present,2,mass,"/"),aligned)
  by_age <- four_tests %*% levels %*% t(pool_weights)
  rows <- expand.grid(contrast=rownames(by_age),stage=colnames(by_age),stringsAsFactors=FALSE)
  list(changes=mutate(rows,value=as.vector(by_age)),
       mass=data.frame(arm=names(mass),eligible=sum(support),mass,lost=1-mass,row.names=NULL))
}
print(estimate(main[["-1"]])$mass)

# 4. The pooled method averages weights before rescaling. Alternatively,
# normalize each split first and average the eight estimates. The same
# DNA pools recur in all splits, so their spread is a sensitivity check.
compare_splits <- function(w,program) {
  estimates <- lapply(w,estimate)
  results <- function(field) bind_rows(lapply(estimates,"[[",field),.id="split") %>%
    mutate(split=as.integer(split),program=program)
  list(changes=results("changes"),mass=results("mass"))
}
estimates <- lapply(programs,function(p) compare_splits(if (p=="main") main else read_splits(p),p))
mass <- bind_rows(lapply(estimates,"[[","mass"))
changes <- bind_rows(lapply(estimates,"[[","changes"))
pooled <- changes %>% filter(split==-1L) %>% select(program,contrast,stage,pooled=value)
separate <- changes %>% filter(split>=0L) %>% group_by(program,contrast,stage) %>%
  summarise(splits=n(),split_mean=mean(value),minimum=min(value),maximum=max(value),.groups="drop")
difference <- inner_join(pooled,separate,by=c("program","contrast","stage"),relationship="one-to-one") %>%
  mutate(difference_pp=split_mean-pooled,sign_change=sign(split_mean)!=sign(pooled))
stopifnot(nrow(difference)==nrow(pooled),all(difference$splits==8))
print(filter(difference,contrast==focal,stage=="adult"))
print(slice_max(difference,abs(difference_pp),n=1))
write_precise(mass,file.path(out,"retained_mass.tsv"))
write_precise(changes,file.path(out,"split_shares.tsv"))
write_precise(difference,file.path(out,"share_order.tsv"))
cat(sum(difference$sign_change),"sign changes in",nrow(difference),"comparisons. Saved tables in",out,"\n")
