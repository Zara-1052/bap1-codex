# 29_methyl/outcomes.R
# Four groups have separate mass denominators. Each library
# supplies one genotype observation after a within-library
# comparison across groups. Preserve the same chromosome sample
# across groups, measurements and ages.
source("29_methyl/four_arms.R")
source("29_residue/marker_outcomes.R")
differences <- rbind(K_at_lowM=c(-1,1,0,0),K_at_highM=c(0,0,-1,1),
     M_at_lowK=c(-1,0,1,0),M_at_highK=c(0,-1,0,1),
     difference_of_differences=c(1,-1,-1,1),
     lowM_highK_minus_highM_lowK=c(0,1,-1,0),high_both_minus_low_both=c(-1,0,0,1),
     K_average=c(-.5,.5,-.5,.5),M_average=c(-.5,-.5,.5,.5))
four_comparisons <- rbind(diag(4),differences)
rownames(four_comparisons)[1:4] <- four_arms
colnames(four_comparisons) <- four_arms
primary_comparisons <- c("K_average","M_average","high_both_minus_low_both",
                          "lowM_highK_minus_highM_lowK","difference_of_differences")
stopifnot(all(rowSums(differences)==0),
    all(differences["K_at_highM",]-differences["K_at_lowM",]==differences["difference_of_differences",]),
    all(differences["M_at_highK",]-differences["M_at_lowK",]==differences["difference_of_differences",]))

# Map the original 29l5 profile onto the requested population.
# Control A and B use complementary H3K27me3 libraries at *both*
# ages. Retain all RNA outcomes, with a whole-gene measurement
# only for the one-site-per-gene cohort.
available_profiles <- function(d,population) {
  panel <- readRDS("29_polycomb/tables/connected/methyl_readouts.rds")
  i <- match(d$landmark,panel$landmark)
  stopifnot(!anyNA(i),!anyDuplicated(i))
  profiles <- lapply(panel$profiles,function(p) {
    p$values <- p$values[i,,drop=FALSE]
    p
  })
  if (population %in% c("control_A","control_B"))
    profiles <- hold_opposite(profiles,substring(population,9L),c("early","adult"))
  if (population=="genes") {
    signals <- fread(file.path(group_root,"gene_signal.tsv.gz"),dec=".")
    samples <- fread(file.path(group_root,"adult_rna_key.tsv"))
    meta <- profiles$rna_25kb$meta
    ids <- samples[match(meta$key,public_name),accession]
    stopifnot(identical(d$landmark,signals$landmark),!anyNA(ids),
              identical(ids,names(signals)[2L+c(3L,5:7,10L,12:14)]))
    profiles$gene_RNA <- list(outcome="gene_RNA",mode="held",scale="meanlog",
                              values=as.matrix(signals[,..ids]),meta=meta)
  }
  profiles
}
hold_opposite <- function(profiles,initial,ages="adult") {
  stopifnot(initial %in% c("A","B"))
  keep <- if (initial=="A") c(3L,4L,7L,8L) else c(1L,2L,5L,6L)
  lapply(profiles,function(x) {
    if (x$outcome %in% ages) {
      x$values <- x$values[,keep,drop=FALSE]
      x$meta <- x$meta[keep]
    }
    x
  })
}

# For a ratio use raw rates, then take logs *after* averaging.
# For a mean log profile 29l5 already applied the appropriate
# transformation to each individual summit.
arm_levels <- function(y,w,chrom,draws,metric) {
  stopifnot(nrow(y)==nrow(w),all(is.finite(y)),min(w)>=0,max(abs(colSums(w)-1))<1e-9)
  mass <- chromosome_totals(w,chrom,draws)
  stopifnot(min(mass)>0)
  level <- crossprod(w,y)
  boot <- lapply(1:4,function(j)chromosome_totals(y*w[,j],chrom,draws)/mass[,j])
  if (metric=="ratio") {
    stopifnot(min(level)>0,min(unlist(boot))>0)
    level <- log2(level)
    boot <- lapply(boot,log2)
  }
  list(level=level,boot=boot)
}
level_difference <- function(first,second) {
  list(level=first$level-second$level,boot=Map("-",first$boot,second$boot))
}
arm_contrast <- function(levels,a) {
  value <- as.numeric(crossprod(a,levels$level))
  use <- which(a!=0)
  boot <- Reduce("+",lapply(use,function(j)a[j]*levels$boot[[j]]))
  list(value=value,boot=boot)
}

# Collect age-specific genotype effects and the adult minus
# early effect. Supplying a reference distribution compares
# two weightings within each outcome library and chromosome draw.
four_outcomes <- function(d,w,profiles,draws,stamp,reference=NULL) {
  fits <- effects <- samples <- list()
  compare <- if (is.null(reference)) rownames(four_comparisons) else primary_comparisons
  for (p in profiles) {
    if (!is.null(reference) && p$mode=="unique") next
    levels <- arm_levels(p$values,w,d$chrom,draws,p$scale)
    if (!is.null(reference)) {
      baseline <- arm_levels(p$values,reference,d$chrom,draws,p$scale)
      levels <- level_difference(levels,baseline)
    }
    for (label in compare) {
      x <- arm_contrast(levels,four_comparisons[label,])
      fit <- reference_fit(x$value,p$meta,x$boot)
      key <- cbind(stamp,outcome=p$outcome,mode=p$mode,scale=p$scale,contrast=label)
      effects[[length(effects)+1L]] <- cbind(key,fit$row)
      if (label %in% four_arms)
        samples[[length(samples)+1L]] <- cbind(key,p$meta[,.(sample=key,condition,collection)],log_level=x$value)
      if (p$outcome %in% c("early","adult")) {
        id <- paste(p$mode,p$scale,label)
        fits[[id]][[p$outcome]] <- fit
        fits[[id]]$key <- key
      }
    }
  }
  for (pair in fits) {
    interaction <- reference_age(pair$early,pair$adult)
    id <- copy(pair$key)
    id[,outcome:="adult_minus_early"]
    effects[[length(effects)+1L]] <- cbind(id,interaction)
  }
  all <- rbindlist(effects,use.names=TRUE)
  if (!is.null(reference)) all[,mode:=NULL]
  list(effects=all,samples=rbindlist(samples))
}
mean_shift <- function(y) {
  n <- ncol(y)%/%2L
  i <- seq_len(n)
  rowMeans(y[,n+i,drop=FALSE]-y[,i,drop=FALSE])
}
