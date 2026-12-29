# 45_acquisition/outside_dna.R
# Link an independent assay to the same dyads as the held-out lab pools.
source("45_acquisition/trajectories.R")
source("45_acquisition/genomic_intervals.R")
source("shared/measurements.R")
source("shared/age_effects.R")
public_pairs <- c("W7_1","T7_1","W7_2","T7_2","W79_1","T79_1","W79_2","T79_2")
outside_table <- function(chromosome,category,mode,manifest) {
  info <- manifest[manifest$chrom==chromosome & manifest$category==category & manifest$mode==mode, ]
  file <- file.path("45_acquisition/outside",paste0(chromosome,"_",category,"_",mode,".rds"))
  stopifnot(nrow(info)==1L,digest::digest(file=file,algo="sha256")==info$sha256)
  x <- readRDS(file)
  stopifnot(nrow(x)==info$windows,!anyDuplicated(x$id),sum(x$n>0)==info$any_cg)
  x
}

# Split selection is performed in the original lab grid. All outcomes
# below use the restricted grid. The pilot only checks the matching male
# control and mutant pools and shares animals with the primary study.
outside_measures <- function(x,early,late,sex,mode,pools) {
  test <- age_roles(early,late,pools)$test
  if (sex!="both") test <- test[,match(sex,c("F","M")),drop=FALSE]
  measures <- list()
  for (form in c("total","hmc")) {
    level <- lapply(1:4,function(i) rowMeans(x[paste0(form,test[i, ]-1L)]))
    measures[paste(form,stage_names,sep="_")] <- level
    measures[[paste0(form,"_adult")]] <- level[[4]]-level[[3]]
    measures[[paste0(form,"_normal")]] <- level[[3]]-level[[1]]
    measures[[paste0(form,"_interaction")]] <- level[[4]]-level[[3]]-level[[2]]+level[[1]]
  }
  if (startsWith(mode,"he")) {
    measures[public_pairs] <- x[public_pairs]
    for (prefix in c("W","T")) {
      form <- if (prefix=="W") "total" else "hmc"
      first <- rowMeans(x[paste0(prefix,"7_",1:2)])
      last <- rowMeans(x[paste0(prefix,"79_",1:2)])
      measures[[paste0(prefix,"7")]] <- first
      measures[[paste0(prefix,"79")]] <- last
      measures[[paste0(prefix,"_older")]] <- last-first
      measures[[paste0("He_minus_ctrl_",prefix)]] <- first-measures[[paste0(form,"_adult_ctrl")]]
      measures[[paste0("He_minus_P12_",prefix)]] <- first-measures[[paste0(form,"_P12_ctrl")]]
    }
  } else {
    stopifnot(sex=="M",mode==paste0("b",3L-late))
    measures$pilot_ctrl <- x$pilot_control
    measures$pilot_mut <- x$pilot_mutant
    measures$pilot <- x$pilot_mutant-x$pilot_control
  }
  as.data.frame(measures)
}

# For a selected set of tiles or summits retain the full sample and
# every chromosome omission. Never reselect loci after an omission.
outside_group <- function(header,chrom,counts,values,i,weight=NULL) {
  if (length(i)<3L) return(NULL)
  if (is.null(weight)) weight <- rep(1,length(i))
  y <- as.matrix(values[i,,drop=FALSE])
  stopifnot(all(is.finite(y)),min(weight)>0,all(counts[i]>0),length(weight)==length(i))
  codes <- match(chrom[i],autosomes)
  stopifnot(!anyNA(codes))
  sums <- rowsum(cbind(n=1,dyads=counts[i],weight=weight,sq=weight^2,y*weight),codes)
  by_chr <- matrix(0,19L,ncol(sums),dimnames=list(autosomes,colnames(sums)))
  by_chr[as.integer(rownames(sums)), ] <- sums
  totals <- jack_totals(by_chr)
  if (min(totals[,"n"])==0) return(NULL)
  means <- totals[,colnames(y),drop=FALSE]/totals[,"weight"]
  stopifnot(max(abs(means[1, ]-colSums(y*weight)/sum(weight)))<1e-7)
  row <- data.frame(header,n=length(i),n_cg=sum(counts[i]),n_chr=nrow(sums),
                    ess=sum(weight)^2/sum(weight^2),weight=sum(weight),as.list(means[1, ]))
  list(row=row,means=means)
}
