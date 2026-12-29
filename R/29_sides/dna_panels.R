# 29_sides/dna_panels.R
# Match the adult H2A.Z tracks and both ages of DNA pools to the
# same ordered list of sites. A CG count of zero stays missing.
source("29_sides/shared_contrasts.R")
dna_roster <- fread(file.path(side_root,"side_dna_samples.tsv"))
variant_roster <- fread(file.path(side_root,"variant_runs.tsv"))
dna_contrasts <- list(P12=which(dna_roster$stage=="P12"),adult=which(dna_roster$stage=="adult"),
   adult_B1=which(dna_roster$stage=="adult" & dna_roster$batch==1L),
   adult_B2=which(dna_roster$stage=="adult" & dna_roster$batch==2L))
for (set in dna_contrasts) {
  n <- length(set)%/%2L
  a <- set[seq_len(n)]
  b <- set[n+seq_len(n)]
  stopifnot(n>=2L,all(dna_roster$condition[a]=="control"),all(dna_roster$condition[b]=="mutant"),
            identical(dna_roster$sex[a],dna_roster$sex[b]),
            identical(dna_roster$batch[a],dna_roster$batch[b]))
}

side_dna <- function(d) {
  values <- as.data.table(tsv_decimal(file.path(side_root,"side_dna_values_8g.tsv.gz")))
  stopifnot(!anyDuplicated(values,by=c("landmark","region","side")))
  signal <- list()
  for (band in bands) for (label in directions) {
    y <- values[region==band & side==label]
    y <- y[match(d$landmark,landmark)]
    stopifnot(identical(y$landmark,d$landmark),all(y$center==d$center))
    a <- as.matrix(y[,paste0(dna_roster$sample_id,"_mc"),with=FALSE])
    b <- as.matrix(y[,paste0(dna_roster$sample_id,"_hmc"),with=FALSE])
    colnames(a) <- colnames(b) <- dna_roster$sample_id
    z <- as.matrix(y[,variant_roster$track,with=FALSE])
    signal[[band]][[label]] <- list(ncg=y$ncg,mc=a,hmc=b,sum=a+b,z=z)
  }
  signal
}

# Pair pools by batch and sex within each age. Report each mark
# separately. All these DNA contrasts use percentage points.
dna_effects <- function(upper,lower) {
  change <- upper-lower
  effects <- differences <- list()
  for (scope in names(dna_contrasts)) {
    i <- dna_contrasts[[scope]]
    n <- length(i)%/%2L
    ctrl <- i[seq_len(n)]
    mut <- i[n+seq_len(n)]
    delta <- change[mut]-change[ctrl]
    differences[[scope]] <- delta
    s <- paired_or_welch(change[i])
    t <- paired_or_welch(change[i],FALSE)
    effects[[scope]] <- data.table(scope=scope,n_pools_per_gt=n,
         high_change=mean(upper[mut])-mean(upper[ctrl]),low_change=mean(lower[mut])-mean(lower[ctrl]),
         high_ctrl=mean(upper[ctrl]),low_ctrl=mean(lower[ctrl]),
         estimate=s$estimate,low=s$low,high=s$high,unpaired_low=t$low,unpaired_high=t$high,
         min_pair=min(delta),max_pair=max(delta))
  }
  contrast <- welch_limits(list(differences$adult,-differences$P12))
  effects$interaction <- data.table(scope="adult_minus_P12",n_pools_per_gt=length(differences$adult),
                  estimate=contrast[1L],low=contrast[2L],high=contrast[3L])
  rbindlist(effects,fill=TRUE)
}

# H2A.Z has five animals in each genotype. Inspect flowcell strata
# separately. A stratum with one animal per genotype gives a point
# estimate without an independent estimate of sampling variance.
variant_effects <- function(panel,w) {
  y <- oriented_pair(w,panel$left$z,panel$right$z)
  high <- colSums(y$upper)
  low <- colSums(y$lower)
  stopifnot(min(high,low)>0)
  contrast <- list(ratio=log2(high/low),
      meanlog=colSums((w[,1L]-w[,2L])*(log2(1+panel$left$z)-log2(1+panel$right$z))))
  observations <- effects <- list()
  for (measure in names(contrast)) {
    v <- contrast[[measure]]
    observations[[measure]] <- variant_roster[,.(sample=track,condition,run=flowcell_lane,contrast=v)]
    for (run in c("all",unique(variant_roster$flowcell_lane))) {
      use <- run=="all" | variant_roster$flowcell_lane==run
      n <- sum(use & variant_roster$condition=="ctrl")
      stopifnot(n>0,2L*n==sum(use))
      t <- paired_or_welch(v[use],FALSE)
      effects[[length(effects)+1L]] <- data.table(measure=measure,run=run,n_control=n,n_mutant=n,
                               effect=t$estimate,low=t$low,high=t$high)
    }
  }
  list(samples=rbindlist(observations,idcol="measure"),effects=rbindlist(effects))
}
