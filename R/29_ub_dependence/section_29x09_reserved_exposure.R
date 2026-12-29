# 29_ub_dependence/section_29x09_reserved_exposure.R
# When held H2AK119ub measurements confirm little change, is there still H3K27me3 separation by K36?
# Unit    one ub fold and one genotype contrast for each H3K27me3 age on the pooled weights
# Inputs  29x05 allocation and verification tables and 29x06 measurements at H3K27ac summits
# Outputs 29_ub_dependence/tables/ pooled flat and split outcomes, weight support, repeated library summaries and fold-level estimates
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x09_reserved_exposure.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/h3k27me3_contrasts.R")
out <- exposure_root
d <- exposure_panel("flat")$d
panels <- read_assays("ac")
draws <- chromosome_draws(d$chrom)
stages <- data.table(group=c("all","all","split"),source=c("plot","counts","counts"))

# 29x09.1  Load one population and inspect the two exposure cutoffs ----
lookup <- function(phase,name) {
  pieces <- if (phase=="split") as.character(0:7) else "all"
  records <- lapply(pieces,function(k)fread(file.path(out,paste0("flat_",k,"_",name)),dec="."))
  rbindlist(records)
}
first <- lookup("all","weights.tsv.gz")[method=="matched" & fold==0L]
print(head(first[,.(landmark,change,held_change,lowU_lowK,highU_lowK)]))
print(first[,.(sites=.N,held=mean(held_change)),by=.(small=abs(change)<=.05)])

# 29x09.2  Test a single exposure selection before pooling ----
# This analysis uses the ratio scale separately for the plotted
# tracks and the direct high-quality fragment counts in each fold.
fold_effects <- function(w,signals,rule,fold,usable) {
  rows <- list()
  for (name in intersect(c("plot","map30"),names(signals))) {
    s <- signals[[name]]
    i <- match(d$landmark,s$landmark)
    stopifnot(!anyNA(i))
    ratio <- log2(crossprod(w,s$values$ratio[i,]))
    contrasts <- k36_contrasts(ratio)
    for (group in names(contrasts)) {
      x <- contrasts[[group]]
      estimate <- age_effect(x[1:8],x[9:16])
      rows[[length(rows)+1L]] <- cbind(method=rule,fold=fold,mode=name,group=group,usable=usable,estimate)
    }
  }
  rbindlist(rows)
}

# 29x09.3  Keep the same library from becoming several observations ----
# A held pair recurs in four of eight selections. Average
# its repetitions first. The pooled genomic weight likewise
# gives each ub selection equal influence.
for (step in seq_len(nrow(stages))) {
  phase <- stages$group[step]
  source <- stages$source[step]
  assays <- if (source=="plot") panels["plot"] else panels
  weights <- lookup(phase,"weights.tsv.gz")
  observed <- lookup(phase,"validation.tsv")
  means <- lookup(phase,"means.tsv.gz")
  support <- lookup(phase,"support.tsv")
  fold_tests <- probes <- exposures <- pooled <- tests <- list()
  for (rule in unique(weights$method)) {
    current <- support[method==rule]
    stopifnot(setequal(current$fold,0:7))
    details <- observed[method==rule]
    stopifnot(!anyDuplicated(details,by=c("held_pair","fold","group")))
    check <- details[,.(n=.N,meanlog=mean(mean_log_difference),logmean=mean(log_mean_ratio),
                  control=mean(control),mutant=mean(mutant)),by=.(held_pair,group)]
    if (rule!="split") stopifnot(all(check$n==4L))
    probes[[rule]] <- cbind(check,method=rule)
    moments <- means[method==rule, lapply(.SD,mean),by=.(fold,variable),.SDcols=four]
    target <- moments[,lapply(.SD,mean),by=variable,.SDcols=four]
    exposures[[rule]] <- cbind(target,method=rule)
    all <- list()
    for (j in 0:7) {
      b <- weights[method==rule & fold==j]
      i <- match(b$landmark,d$landmark)
      n <- if (rule=="split") 36L else 1L
      stopifnot(!anyNA(i),!anyDuplicated(i),all(b$fold_n==n),uniqueN(b$supported)==1L,
          b$supported[1L]==current[fold==j,.N])
      w <- matrix(0,nrow(d),4L,dimnames=list(d$landmark,four))
      w[i,] <- as.matrix(b[,..four])
      small <- b$lowU_lowK+b$lowU_highK>0
      half <- if (rule=="narrow") .025 else .05
      stopifnot(max(abs(colSums(w)-1))<1e-8,all(abs(b$change[small])<=half+1e-10),
             all(b$change[!small]>=.20-1e-10))
      held <- as.vector(crossprod(w[i,],b$held_change))
      stopifnot(max(abs(held-as.numeric(moments[fold==j & variable=="checked",..four])))<1e-7)
      all[[j+1L]] <- w
      fold_tests[[length(fold_tests)+1L]] <- fold_effects(w,assays,rule,j,b$supported[1L])
    }

    # 29x09.4  Apply one pooled distribution to all available scales ----
    # Some sites are small-change in one split and rising in
    # another. The overlap count records multiple positive arms.
    average <- Reduce("+",all)/length(all)
    stopifnot(length(all)==8L,max(abs(colSums(average)-1))<1e-9)
    selected <- rowSums(average)>0
    pooled[[rule]] <- cbind(as.data.table(average[selected,]),method=rule,landmark=d$landmark[selected])
    for (name in names(assays)) {
      s <- assays[[name]]
      i <- match(d$landmark,s$landmark)
      stopifnot(!anyNA(i))
      for (metric in names(s$values)) {
        stamp <- data.table(method=rule,mode=name,scale=metric,n_sites=nrow(d),folds=length(all),
              n_used=sum(selected),ngenome=uniqueN(d$chrom),overlap=sum(rowSums(average>0)>1L))
        tests[[length(tests)+1L]] <- estimate_four(s$values[[metric]][i,],average,s$ids,d$chrom,metric,draws,stamp)
      }
    }
  }
  estimates <- rbindlist(lapply(tests,"[[","estimates"))
  samples <- rbindlist(lapply(tests,"[[","samples"))
  print(estimates[scale=="ratio" & mode %in% c("plot","map30"),
       .(method,mode,contrast,adult,adult_low,adult_high,adult_chr_low,adult_chr_high)])
  prefix <- file.path(out,paste0("flat_",phase,"_",source,"_"))
  write_precise(estimates,paste0(prefix,"effects.tsv"))
  write_precise(samples,paste0(prefix,"samples.tsv.gz"))
  write_precise(rbindlist(fold_tests),paste0(prefix,"folds.tsv"))
  write_precise(rbindlist(pooled),paste0(prefix,"weights.tsv.gz"))
  write_precise(rbindlist(probes),paste0(prefix,"held.tsv"))
  write_precise(rbindlist(exposures),paste0(prefix,"exposure.tsv"))
}
cat("Saved the three outcome series in",out,"\n")
