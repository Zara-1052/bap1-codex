# 62_mixture_critique/pool_strands.R
# Track both strands and both assays for the same three-mouse pool.
source("62_mixture_critique/dna_inputs.R")
source("58_evoc/paired_assays.R")
pair_keys <- c("F1","F2","M1","M2")
chemical_fields <- c("T","M","H","EM")
sampling_fields <- c(chemical_fields,"M_minus_H","M_minus_halfT")

# In paired_strands(), EM rows are already reordered from the original
# male-first panel to the evoC female-first order via 24 donor tags.
# The relevant minimum is over two strands by two pools in EACH assay.
pair_depth <- function(d,key) {
  j <- match(key,pair_keys)
  e <- j+8L
  stopifnot(d$samples$em[j]==paste0("ctrl_",key),
            d$samples$em[j+4L]==paste0("mut_",key),
            d$pools$condition[e]=="control",d$pools$condition[e+4]=="mutant",
            d$pools$sample_id[e]==d$samples$adult[j],
            d$pools$sample_id[e+4L]==d$samples$adult[j+4L])
  evo <- pmin(d$each[,e],d$each[,e+4L])
  em <- pmin(d$em_depth[,j,1],d$em_depth[,j,2],d$em_depth[,j+4L,1],d$em_depth[,j+4L,2])
  data.frame(evo,em,both=pmin(evo,em))
}
# For the rescreen the archived calculation subtracts strands first,
# then pools. For sampling it subtracts pools first, then strands.
# Both measure how the plus-minus gap changes in mutants.
paired_response <- function(d,key,sites,subtract_first=c("strand","pool")) {
  first <- match.arg(subtract_first)
  j <- match(key,pair_keys)
  e <- j+8L
  if (first=="strand") {
    evo_ctrl <- d$value[sites,e,1,1:3]-d$value[sites,e,2,1:3]
    evo_mut <- d$value[sites,e+4L,1,1:3]-d$value[sites,e+4L,2,1:3]
    em_ctrl <- d$em[sites,j,1]-d$em[sites,j,2]
    em_mut <- d$em[sites,j+4L,1]-d$em[sites,j+4L,2]
    changes <- cbind(evo_mut-evo_ctrl,EM=em_mut-em_ctrl)
  } else {
    evo_change <- d$value[sites,e+4L,,1:3]-d$value[sites,e,,1:3]
    em_change <- d$em[sites,j+4L,]-d$em[sites,j,]
    changes <- cbind(evo_change[,1,]-evo_change[,2,],EM=em_change[,1]-em_change[,2])
  }
  stopifnot(identical(colnames(changes),chemical_fields),all(is.finite(changes)))
  changes
}
# Match the half-open 500 bp window containing each reference C.
# A single window can contribute several CpGs to the regression.
window_membership <- function(panel,grid) {
  anchor <- match(grid$chrom,autosomes)*1e9+grid$start
  opportunity <- match(panel$chrom,autosomes)*1e9+panel$start
  stopifnot(!anyNA(anchor),!anyNA(opportunity),!anyDuplicated(anchor),
            all(panel$pos0%/%500L*500L==panel$start))
  data.frame(site=seq_len(nrow(panel)),panel[c("chrom","pos0","start","tail","background")],
             window=match(opportunity,anchor))
}
# No chromosome omission here. Fit each of four strand outcomes using
# the signed orientation scores in chapter 57. Check all seven columns.
rescreen_fit <- function(d,key,sites) {
  x <- d$design[sites,]
  y <- paired_response(d,key,sites,"strand")
  fit <- lm.fit(x,y)
  condition <- kappa(x,exact=TRUE)
  stopifnot(nrow(x)>=500L,fit$rank==7L,condition<100)
  list(sites=sites,rank=fit$rank,condition=condition,coefficients=fit$coefficients)
}
