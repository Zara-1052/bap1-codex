# 69_granule_dna/neighbor_models.R
# A neighboring-site model controls for each window's mean and gives
# each window equal total weight. The 53 helpers construct and solve
# the same normal equations on forward/reverse-averaged word scores.
source("53_sequence/within_window.R")
source("69_granule_dna/measurement_tables.R")
source("69_granule_dna/endpoint_counts.R")
source("45_acquisition/genomic_intervals.R")

neighbor_outcomes <- function(merged) {
  p7 <- merged[,"P7_BS"]
  p21 <- merged[,"P21_BS"]
  m7 <- merged[,"P7_OxBS"]
  m21 <- merged[,"P21_OxBS"]
  cbind(P7_T=p7,P7_M=m7,P21_T=p21,P21_M=m21,P7_H=p7-m7,P21_H=p21-m21,
        development_T=p21-p7,development_M=m21-m7,development_H=(p21-m21)-(p7-m7))
}

# First enforce chemical support, then exclude a complete window
# if fewer than two different dyads survive. Group labels are constant
# within a window for a given laboratory screen.
neighbor_ids <- function(eligible,region) {
  good <- which(eligible)
  sizes <- rle(region[good])$lengths
  good[rep(sizes>=2L,sizes)]
}
direct_fit <- function(x,y,region) {
  n <- rle(region)$lengths
  id <- rep(seq_along(n),n)
  observations <- cbind(x[,model_terms$common],y)
  center <- rowsum(observations,id,reorder=FALSE)/n
  weighted <- (observations-center[id,])/sqrt(n[id])
  lm.fit(weighted[,model_terms$common],weighted[,colnames(y)])$coefficients
}

# Fit at every deletion using additive chromosome contributions.
# Check the level and all slopes for the chemical identity H = T - M.
neighbor_fits <- function(x,y,chr,region,check=FALSE) {
  groups <- split(seq_along(chr),factor(chr,levels=1:19))
  terms <- lapply(groups,function(j) within_moments(x[j,],y[j,],region[j]))
  total <- Reduce("+",terms)
  stopifnot(abs(total["level","weight"]-length(unique(region)))<1e-5)
  by_chrom <- c(list(full=total),setNames(lapply(terms,function(a) total-a),autosomes))
  fits <- lapply(by_chrom,function(m) fit_moments(m,models="common"))
  if (check) {
    explicit <- direct_fit(x,y,region)
    difference <- max(abs(explicit-fits$full[paste("common",model_terms$common),]))
    stopifnot(difference<1e-7)
    cat("Direct centered fit across",nrow(y),"dyads, maximum difference",difference,"\n")
  }
  coefficients <- simplify2array(fits)
  stopifnot(max(abs(coefficients[,"P7_T",]-coefficients[,"P7_M",]-coefficients[,"P7_H",]))<1e-8,
            max(abs(coefficients[,"P21_T",]-coefficients[,"P21_M",]-coefficients[,"P21_H",]))<1e-8)
  coefficients
}

# Report only complete four-screen comparisons. Full and omitted values
# are saved separately for every fitted screen, even for incomplete sets.
neighbor_intervals <- function(coefficients,rule,group) {
  if (!setequal(names(coefficients),granule_screens)) return(NULL)
  avg <- Reduce("+",coefficients)/4
  terms <- strsplit(dimnames(avg)[[1]]," ",fixed=TRUE)
  labels <- data.frame(rule,group,method=vapply(terms,"[[","",1L),term=vapply(terms,"[[","",2L))
  labels <- labels[rep(seq_len(nrow(labels)),each=dim(avg)[2]),]
  matrix_of_values <- function(k) as.vector(t(avg[,,k]))
  values <- t(vapply(1:20,matrix_of_values,numeric(nrow(labels))))
  colnames(values) <- rep(dimnames(avg)[[2]],length(terms))
  interval <- genomic_interval(values)
  screens <- vapply(coefficients[granule_screens],function(a) as.vector(t(a[,,1])),numeric(nrow(labels)))
  colnames(screens) <- paste0("screen",granule_screens)
  data.frame(labels,endpoint=interval$measure,interval[c("value","lo","hi")],screens,row.names=NULL)
}
