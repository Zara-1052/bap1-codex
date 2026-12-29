# 61_state_mixture/section_61v_verify_ratios.R
# Can we verify the incompatible ratio sets from raw counts without repeating the optimization?
# Unit: a matrix entry for one mutant and one control state in a weighted set of inequalities.
# Inputs: 42a aggregate counts, 61a–d measurements, 61p weights and 61t certificates.
# Outputs: 61_state_mixture/tables/proof_checks.tsv, proof_values.tsv.gz and proof_contrasts.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61v_verify_ratios.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/independent_certificates.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
states <- read.delim(file.path(out,"states.tsv"))
quarters <- read.delim(file.path(out,"pseudotime.tsv"))
counts <- readRDS("42_lineage/tables/counts.rds")
fine <- readRDS(file.path(out,"fine.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
matched <- read.delim(file.path(out,"match_reference.tsv.gz"))
weights <- readRDS(file.path(out,"match_reference_weights.rds"))
summary <- read.delim(file.path(out,"paired_primary.tsv"))
tests <- read.delim(file.path(out,"paired_primary_observations.tsv.gz"))
certificates <- read.delim(file.path(out,"paired_primary_proof.tsv.gz"))
outer_weights <- read.delim(file.path(out,"paired_primary_outer.tsv.gz"))
data.table::setDTthreads(1L)

# 1. Independently reconstruct the numerator, comparison and standard error
# for each unique group pair using the full peak order, counts and weights.
anchor <- elements$clear & elements$away
raw <- readRDS(file.path(out,"insertions/elements_end.rds"))
stopifnot(all(raw$id==seq_len(nrow(elements))-1L))
bulk <- as.matrix(raw[bulk_names])
measured <- sweep(bulk,2,colMeans(bulk[anchor,]),"/")
origins <- c(F="M",M="F")
profiles <- contrasts <- list()
for (arm in names(origins)) {
  normal <- direct_profiles(origins[arm],elements,anchor,states,quarters,counts,fine)
  d <- direct_samples(arm,normal,measured,anchor,panels,matched,weights)
  profiles[[arm]] <- d$reference
  labels <- unique(tests$name[tests$train==arm])
  contrasts[[arm]] <- do.call(rbind,lapply(labels,function(name) {
    keys <- strsplit(name,"__",fixed=TRUE)[[1]]
    data.frame(train=arm,name=name,t(direct_contrast(d$measured[keys,])))
  }))
}
contrasts <- do.call(rbind,contrasts)
write_precise(contrasts,file.path(out,"proof_contrasts.tsv"))

# 2. Restore each sparse matrix with states on the correct axes. A single
# permutation of one axis changes the result even though totals remain one.
keys <- c("train","reference","mode","split","assay","classes","origin","rule","scope")
key <- function(d) do.call(paste,c(d[keys],sep="/"))
stopifnot(!anyDuplicated(summary[keys]))
summary <- summary[do.call(order,c(summary[keys],method="radix")),]
test_key <- key(tests)
outer_key <- key(outer_weights)
proof_key <- key(certificates)
checks <- positive <- list()
for (k in seq_len(nrow(summary))) {
  trial <- summary[k,]
  label <- key(trial)
  test <- tests[test_key==label,]
  weighted <- outer_weights[outer_key==label,]
  proof <- certificates[proof_key==label,]
  profile <- profiles[[trial$train]]
  classes <- if (trial$classes=="states") state_names else setdiff(colnames(profile),c("P63mat","P14diff","P14mat"))
  n <- length(classes)
  stopifnot(nrow(test)==trial$n_ratios,n==trial$n_states,!anyDuplicated(weighted[c("case","control")]))
  Z <- matrix(0,n,n,dimnames=list(classes,classes))
  Z[cbind(weighted$case,weighted$control)] <- weighted$value
  stopifnot(abs(sum(Z)-1)<1e-8,min(Z)>=0,sum(svd(Z,nu=0,nv=0)$d>1e-7)==trial$rank)
  family <- if (trial$rule=="simultaneous") nrow(test) else 1L
  critical <- qt(1-.025/family,9L)
  observations <- contrasts[contrasts$train==trial$train,]
  observations <- observations[match(test$name,observations$name),]
  stopifnot(max(abs(test$se-observations$se),abs(test$effect-observations$effect),
                abs(test$allowed-critical*observations$se))<=2e-10)

  # 3. Recover the two inequalities per contrast directly as square matrices.
  inequalities <- list()
  excess <- numeric(nrow(test))
  for (i in seq_len(nrow(test))) {
    name <- test$name[i]
    arms <- strsplit(name,"__",fixed=TRUE)[[1]]
    a <- profile[arms[1],classes]
    b <- profile[arms[2],classes]
    predicted <- as.numeric(log2((a%*%Z%*%b)/(b%*%Z%*%a)))
    stopifnot(abs(predicted-test$outer_prediction[i])<=2e-8)
    diff <- observations$effect[i]
    allowance <- critical*observations$se[i]
    excess[i] <- abs(predicted-diff)-allowance
    product <- outer(a,b)
    inequalities[[paste("upper",name)]] <- (product-2^(diff+allowance)*t(product))/max(product)
    inequalities[[paste("lower",name)]] <- (2^(diff-allowance)*t(product)-product)/max(product)
  }
  stopifnot(max(excess)<=trial$extra_hi+.001,(nrow(proof)==0L)==trial$compatible_outer)

  # 4. Every admissible Z must have a nonpositive weighted sum of these
  # rows. A strictly positive coefficient at every state pair contradicts it.
  minimum <- NA_real_
  if (nrow(proof)>0L) {
    stopifnot(min(proof$weight)>=0,abs(sum(proof$weight)-1)<1e-8)
    coefficients <- matrix(0,n,n)
    for (i in seq_len(nrow(proof))) {
      term <- proof$term[i]
      row <- if (term %in% names(inequalities)) inequalities[[term]] else direct_prior(term,classes)
      coefficients <- coefficients+proof$weight[i]*row
    }
    minimum <- min(coefficients)
    stopifnot(minimum>1e-9,abs(minimum-trial$certificate_margin)<=1e-9)
    if (trial$origin=="free" && trial$scope=="all" && trial$rule=="simultaneous") {
      positive[[length(positive)+1L]] <- data.frame(train=trial$train,classes=trial$classes,
        mutant=rep(classes,each=n),control=classes,value=as.vector(t(coefficients)))
    }
  }
  checks[[k]] <- data.frame(trial[keys],n=nrow(test),terms=nrow(proof),combinations=n*n,
                            minimum=minimum,largest_outer_excess=max(excess))
}
checks <- do.call(rbind,checks)
write_precise(checks,file.path(out,"proof_checks.tsv"))
write_precise(do.call(rbind,positive),file.path(out,"proof_values.tsv.gz"))
cat(nrow(checks),"systems checked,",sum(!is.na(checks$minimum)),"positive certificates.\n")
cat("Smallest positive coefficient",min(checks$minimum,na.rm=TRUE),". Saved to",out,"\n")
