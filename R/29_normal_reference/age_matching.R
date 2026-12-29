# 29_normal_reference/age_matching.R
# The selecting pair defines the exposure. The other P94
# sample may enter the matching model, which leaves only
# the second P12 sample wholly outside that design.
source("29_normal_reference/age_projection.R")
source("29_polycomb/overlap_weights.R")
normal_rules <- c("raw","genomic","normal","P63","P78","normal_P63","normal_P78")
normal_halves <- c(P63="A",P78="B")
control_age <- function(rule) {
  field <- sub("^normal_","",rule)
  if (field %in% names(normal_halves)) field else "none"
}
measurement_group <- function(group) {
  if (group=="long") {
    genes <- normal_counts("long")$d
    # Reproduce the decimal transfers at their original boundaries.
    # The piece ratios first enter the predictor table. The retained
    # fraction passes through the gene table and the joint mark table.
    pieces <- readRDS("29_me1_prediction/tables/coding_piece_areas.rds")
    ancestry <- match(pieces$id,genes$id)
    fields <- c("GC","CG","hidden","unresolved")
    stopifnot(!anyNA(ancestry),all(rowsum(pieces$width,ancestry)==genes$retained_bp))
    ratio <- rowsum(as.matrix(pieces[,..fields]),ancestry)/genes$retained_bp
    input <- reparse_decimal(as.data.frame(ratio))
    fraction <- reparse_decimal(reparse_decimal(genes[,.(fraction=retained_bp/gene_bp)]))$fraction
    stopifnot(max(abs(as.matrix(input)-as.matrix(genes[,..fields])))<1e-10,
              max(abs(fraction-genes$fraction))<1e-10)
    genes[,(fields):=input]
    genes[["fraction"]] <- fraction
    return(genes[expressed & gene_bp>=100000L])
  }
  stopifnot(group=="sites")
  d <- normal_counts("sites")$d
  mask <- fread("29_polycomb/tables/window_rna/mask_units.tsv.gz")[panel=="summit" & region=="center"]
  mask <- mask[match(d$landmark,key)]
  stopifnot(identical(d$chrom,mask$chrom),all(mask$bp==4001L))
  d[["hidden"]] <- reparse_decimal(mask[,.(hidden=masked/bp)])$hidden
  # The source feature was log(1 + near-window reference CpGs).
  near <- as.data.table(readRDS("03_regions/panels/ub_near.rds"))
  near <- near[match(d$row,row)]
  stopifnot(identical(d$chrom,near$chrom),all(d$center==near$center))
  np <- reticulate::import("numpy",convert=FALSE)
  original_log1p <- function(x) as.numeric(reticulate::py_to_r(np$log1p(as.numeric(x))))
  d[["lnref"]] <- original_log1p(near$nref)
  d[["lntss"]] <- original_log1p(d$tss_dist)
  d
}

# Match original and quadratic terms in measured units. Only
# the mature reference outside selection enters 'normal'.
# A collection-specific adjustment adds both individual controls.
baseline_features <- function(group,d) {
  if (group=="long") {
    x <- as.matrix(d[,.(GC,CG,hidden,unresolved,fraction)])
    # Match the earlier elementary natural log to avoid changing
    # the last bit of a near-separating design.
    np <- reticulate::import("numpy",convert=FALSE)
    natural <- function(v) as.numeric(reticulate::py_to_r(np$log(as.numeric(v))))
    x <- cbind(x,length=natural(d$gene_bp),retained=natural(d$retained_bp))
  } else x <- as.matrix(d[,.(gc,lnref,hidden,lntss,protein_body,cgi)])
  storage.mode(x) <- "double"
  squared <- x[,apply(x,2L,uniqueN)>2L,drop=FALSE]^2
  colnames(squared) <- paste0(colnames(squared),"_square")
  cbind(x,squared)
}
quarter_design <- function(basic,levels,rule,held_p94) {
  if (rule=="raw") return(basic[,integer(),drop=FALSE])
  design <- basic
  if (startsWith(rule,"normal")) {
    z <- levels$normal[,held_p94+2L]
    design <- cbind(design,normal_mature=z,normal_mature_sq=z^2)
  }
  age <- control_age(rule)
  if (age!="none") {
    i <- halves[[normal_halves[[age]]]][1:2]
    m <- levels$me1[,i]
    design <- cbind(design,control_0=m[,1L],control_sq_0=m[,1L]^2,
                control_1=m[,2L],control_sq_1=m[,2L]^2,control_mean_square=rowMeans(m)^2)
  }
  stopifnot(all(is.finite(design)),!anyDuplicated(colnames(design)))
  design
}
# Take ties with their respective outer quarter. Each selected
# position enters one arm in this split, possibly the other in
# another split. Return the exact training rows and thresholds.
age_quarters <- function(y,early,late) {
  exposure <- y[,late+2L]-y[,early]
  bounds <- quantile(exposure,c(.25,.75),names=FALSE)
  stopifnot(bounds[1L]<bounds[2L])
  high <- exposure>=bounds[2L]
  low <- exposure<=bounds[1L]
  i <- which(high | low)
  list(exposure=exposure,i=i,case=high[i],bounds=bounds,n_high=sum(high),n_low=sum(low))
}
age_match <- function(choice,features,levels,early,late,rule) {
  m <- features[choice$i,,drop=FALSE]
  fit <- overlap_weights(choice$case,m)
  w <- matrix(0,nrow(features),2L,dimnames=list(NULL,c("upper","lower")))
  w[choice$i,] <- cbind(fit$high,fit$low)
  ess <- 1/colSums(w^2)
  if (min(ess)<20 || max(w)>.15) balance_failure("Effective group size below 20 or weight >0.15")
  gap <- function(value) sum(value*(w[,1L]-w[,2L]))
  first <- levels$normal[,3L-early]
  last <- levels$normal[,5L-late]
  diagnostics <- data.table(selected=gap(choice$exposure),unused_P12=gap(first),other_P94=gap(last),
      other_age=gap(last-first),control_P63=gap(rowMeans(levels$me1[,1:2])),
      control_P78=gap(rowMeans(levels$me1[,3:4])),high_ess=ess[1L],low_ess=ess[2L],
      max_weight=max(w),features=ncol(m),max_smd=max(c(0,abs(fit$balance$weighted_smd))))
  if (startsWith(rule,"normal")) stopifnot(abs(diagnostics$other_P94)<1e-6)
  age <- control_age(rule)
  if (age!="none") stopifnot(abs(diagnostics[[paste0("control_",age)]])<1e-6)
  list(weights=w,summary=diagnostics,diagnostic=fit$balance)
}
