# 61_state_mixture/library_effects.R
# Biological replicates, marker ratios and genomic sensitivity.
# The twelve columns are in 61a order, including March then July within genotype.
pool_rows <- list(March=which(batch=="March"),July=which(batch=="July"))
genotype_weight <- ifelse(mutant,1/6,-1/6)
df_library <- length(mutant)-3L
t_library <- qt(.975,df_library)

# Choose three of six preparations as mutant within each collection.
# Row order follows the Cartesian product, varying July fastest.
march <- t(combn(pool_rows$March,3L))
july <- t(combn(pool_rows$July,3L))
label_pairs <- cbind(march[rep(seq_len(nrow(march)),each=nrow(july)),],
                     july[rep(seq_len(nrow(july)),times=nrow(march)),])
assignments <- matrix(-1/6,nrow(label_pairs),length(mutant),dimnames=list(NULL,bulk_names))
assignments[cbind(rep(seq_len(nrow(label_pairs)),ncol(label_pairs)),as.vector(label_pairs))] <- 1/6
observed_assignment <- which(rowSums(sweep(assignments,2,genotype_weight,"=="))==length(mutant))
stopifnot(length(observed_assignment)==1L,all(abs(colSums(assignments))<1e-12))

# Input rows are panels or within-library contrasts. Centering on each
# collection and fitting the shared effect is the OLS model y ~ batch + mutant.
library_effect <- function(y,exact=TRUE) {
  if (is.null(dim(y))) y <- matrix(y,nrow=1L)
  stopifnot(ncol(y)==12L,all(is.finite(y)))
  effect <- as.numeric(y%*%genotype_weight)
  centered <- y
  for (idx in pool_rows) centered[,idx] <- y[,idx,drop=FALSE]-rowMeans(y[,idx,drop=FALSE])
  residual <- centered-outer(effect,as.numeric(mutant)-.5)
  se <- sqrt(rowSums(residual^2)/(df_library*sum((mutant-.5)^2)))
  within_batch <- function(group) {
    rowMeans(y[,batch==group & mutant,drop=FALSE])-rowMeans(y[,batch==group & !mutant,drop=FALSE])
  }
  ctrl <- y[,!mutant,drop=FALSE]
  mut <- y[,mutant,drop=FALSE]
  result <- data.frame(effect=effect,se=se,lo=effect-t_library*se,hi=effect+t_library*se,
    ctrl_mean=rowMeans(ctrl),mut_mean=rowMeans(mut),march=within_batch("March"),july=within_batch("July"))
  if (exact) {
    result$permutations <- rowSums(abs(y%*%t(assignments))>=abs(effect)-1e-10)
    result$sep_up <- apply(mut,1,min)>apply(ctrl,1,max)
    result$sep_down <- apply(mut,1,max)<apply(ctrl,1,min)
  }
  rownames(result) <- NULL
  result
}

# One estimate per omitted autosome. The standard error here concerns
# genomic composition, conditional on the same animals in every omission.
chromosome_interval <- function(full,omissions) {
  if (is.null(dim(omissions))) omissions <- matrix(omissions,nrow=1L)
  stopifnot(ncol(omissions)==19L,all(is.finite(omissions)),nrow(omissions)==length(full))
  se <- sqrt(18/19*rowSums((omissions-rowMeans(omissions))^2))
  data.frame(chr_se=se,chr_lo=full-qt(.975,18)*se,chr_hi=full+qt(.975,18)*se,
             omit_min=apply(omissions,1,min),omit_max=apply(omissions,1,max))
}

# Assays vary either point definition, duplicate handling or length stratum.
bulk_counts <- function(assay="end",panel="elements",out="61_state_mixture/tables") {
  x <- readRDS(file.path(out,"insertions",paste0(panel,"_",assay,".rds")))
  stopifnot(identical(x$id,seq_len(nrow(x))-1L))
  as.matrix(x[,bulk_names])
}

# Reject an overlapping contrast at construction. This rule does not
# make different comparisons that share sites independent of each other.
pair_record <- function(d,pair,kind,arm="fixed",split="none") {
  stopifnot(!anyDuplicated(d$name))
  r <- d[match(pair,d$name),]
  stopifnot(!anyNA(r$panel_id),!length(intersect(r$ordered_ids[[1]],r$ordered_ids[[2]])))
  data.frame(mode=r$mode[1],kind=kind,arm=arm,split=split,name=paste(pair,collapse="__"),
             a=r$panel_id[1],b=r$panel_id[2],n1=r$number[1],n2=r$number[2])
}
contrast_pairs <- function(panels) {
  tags <- c("GC_mature_P63","GC_mature_P14","GC_diff_P14","GC_mature_P4P7",
            "GC_diff_P4P7","GCP_postnatal")
  published <- list(c(1,2),c(1,3),c(2,4),c(3,5),c(4,6),c(1,6))
  result <- list()
  for (context in sort(unique(panels$mode))) {
    d <- panels[panels$mode==context,]
    for (code in screens) for (pair in target_pairs) {
      result[[length(result)+1L]] <- pair_record(d[d$split==code,],pair,"target",split=code)
    }
    for (sex in series) for (pair in state_pairs) {
      names <- c(paste(pair,collapse="_vs_"),paste(rev(pair),collapse="_vs_"))
      result[[length(result)+1L]] <- pair_record(d[d$arm==sex & d$kind=="pair",],names,"pair",arm=sex)
    }
    for (pair in published) {
      result[[length(result)+1L]] <- pair_record(d[d$kind=="published",],tags[pair],"published")
    }
  }
  do.call(rbind,result)
}

# A held-out laboratory collection supplies 3 + 3 independent preparations.
# For these tests the exact reference contains 20 possible assignments.
single_collection <- function(y,collection) {
  use <- batch==collection
  ctrl <- y[use & !mutant]
  mut <- y[use & mutant]
  selected <- y[use]
  stopifnot(length(ctrl)==3L,length(mut)==3L,all(is.finite(selected)))
  effect <- mean(mut)-mean(ctrl)
  se <- sqrt((var(ctrl)+var(mut))/3)
  permutation <- combn(6L,3L,function(i) (2*sum(selected[i])-sum(selected))/3)
  data.frame(effect=effect,se=se,lo=effect-qt(.975,4)*se,hi=effect+qt(.975,4)*se,
    ctrl_mean=mean(ctrl),mut_mean=mean(mut),permutations=sum(abs(permutation)>=abs(effect)-1e-10),
    sep_up=min(mut)>max(ctrl),sep_down=max(mut)<min(ctrl))
}
