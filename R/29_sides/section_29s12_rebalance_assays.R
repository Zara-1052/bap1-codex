# 29_sides/section_29s12_rebalance_assays.R
# Do additional marks, transcription or shared mice change which flank is chosen?
# Unit    one summit, distance, adjustment set and allocation of the six H3K36me2 pairs
# Inputs  29s01 and 29s02 side measurements and split rules, 29s09 CpG and variant data, 29s11 RNA, 29k metadata
# Outputs 29_sides/tables/ side_adjusted rosters, individual assignments, covariate differences and weights
# From research/R in mariner_env run
# Rscript 29_sides/section_29s12_rebalance_assays.R

library(data.table)
setDTthreads(1L)
source("29_sides/side_selection.R")
source("29_sides/dna_panels.R")
out <- side_root
d <- side_sites()
k36 <- side_k36()
dna <- side_dna(d)
rna <- readRDS(file.path(out,"paired_flank_rna.rds"))$flanks
animals <- fread("29_k36/tables/k36_metadata.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s12.1  Add control DNA fractions and signed differences of squares ----
# Keep adult batch 1 and 2 separate so one batch can later test a
# relation after balancing baseline DNA levels in the other batch.
# The square is applied to the control mean on each side separately.
complete <- list()
for (band in bands) {
  y <- dna[[band]]
  complete[[band]] <- pmin(y$left$ncg,y$right$ncg)>=1L
  for (b in 1:2) {
    controls <- which(dna_roster$stage=="adult" & dna_roster$condition=="control" & dna_roster$batch==b)
    stopifnot(length(controls)==2L)
    for (mark in c("mc","hmc")) {
      left <- rowMeans(y$left[[mark]][,controls])
      right <- rowMeans(y$right[[mark]][,controls])
      name <- side_field(band,paste0(mark,"_b",b))
      d[,(c(name,paste0(name,"_sq"))):=list(right-left,right^2-left^2)]
    }
  }
  # RNA is CPM and H2A.Z is a plotted height. Use the relevant
  # offset before comparing either controls or genotype changes.
  stopifnot(identical(rownames(rna[[band]]$left),d$landmark))
  for (mark in c("rna","z")) {
    if (mark=="rna") {
      left <- rna[[band]]$left
      right <- rna[[band]]$right
      pseudo <- .25
    } else {
      left <- y$left$z
      right <- y$right$z
      pseudo <- 1
    }
    diff <- log2(right+pseudo)-log2(left+pseudo)
    n <- ncol(diff)%/%2L
    control <- diff[,seq_len(n)]
    mutant <- diff[,n+seq_len(n)]
    fields <- side_field(band,paste0(mark,c("_c2","_d2")))
    d[,(fields):=list(ordered_mean(control),ordered_mean(mutant-control))]
  }
}

# 29s12.2  Keep pair 1 out of both selection and baseline adjustment ----
# Mouse tags 3200 and 3201 occur in both K36 assays. The no_pair1
# analysis keeps exactly the allocations where this pair validates.
shared <- animals[tag %in% c(3200L,3201L)]
print(shared[,.(tag,mark,condition,rep)])
stopifnot(nrow(shared)==4L,all(shared$rep==1L))
separate <- vapply(k36_roles(),function(x)1L %in% x$checked,TRUE)
stopifnot(sum(separate)==12L)

# 29s12.3  Evaluate a series of explicitly nested adjustments ----
# The full_K27 case deliberately conditions on the outcome. Read
# that model as a balance diagnostic. The without_k36 variant still
# uses K36 to nominate a side and drops only its control covariate.
baseline <- c("ub_c","ac_c","atac_c","gc","cg")
alternatives <- list(k36_only=character(),baseline=baseline,with_ub=c(baseline,"ub_d"),
                     with_ac=c(baseline,"ac_d"),without_k36=local_fields)
b1 <- c("mc_b1","mc_b1_sq","hmc_b1","hmc_b1_sq")
b2 <- sub("_b1","_b2",b1)
variant <- c("z_c2","z_d2")
transcript <- c("rna_c2","rna_d2")
context <- c(variant,"atac_d","P7","P21","P21_k36","P21_ac","P7_ac")
models <- list(no_pair1=character(),z=variant,b1=b1,b2=b2,rna=transcript,
     full_no_rna=c(context,b1),full=c(context,b1,transcript),
     full_K27=c(context,b1,transcript,"me3_c","me3_d"),full_B2=c(context,b2,transcript))
for (label in names(alternatives)) models[[label]] <- character()
audit_fields <- c(local_fields,variant,transcript,setdiff(context,variant),
                "me3_c","me3_d","e_me3_d",b1,b2)
fields <- unlist(lapply(bands,side_field,name=audit_fields))
write_precise(d[,c("landmark",fields),with=FALSE],file.path(out,"adjustment_data.tsv.gz"))
plans <- expand.grid(scope=names(models),band=bands,stringsAsFactors=FALSE)
adjust_sides <- function(i) {
  band <- plans$band[i]
  scope <- plans$scope[i]
  extra <- models[[scope]]
  terms <- if (scope %in% names(alternatives)) alternatives[[scope]] else local_fields
  mask <- if (any(extra %in% c(b1,b2))) complete[[band]] else rep(TRUE,nrow(d))
  x <- d[mask]
  splits <- k36_splits(k36[[band]][mask,,,drop=FALSE])
  if (scope=="no_pair1") splits <- splits[separate]
  if (scope=="without_k36") splits <- lapply(splits,function(x) {
    x$control <- NULL
    x
  })
  fit <- side_comparison(x,"k36me2",band,"local",.25,splits,terms,extra)
  fit$audit[,scope:=scope]
  if (is.null(fit$weights)) return(fit)
  fit$weights <- fit$weights[,.(scope=scope,region,landmark,left,right)]
  b <- fit$weights

  # 29s12.4  Retain diagnostics for included and omitted variables ----
  # Restrict each diagnostic to sites with the source measurement.
  # A variable used for balancing should average to zero across sides.
  fit$variables <- rbindlist(lapply(audit_fields,function(field) {
    value <- x[[side_field(band,field)]]
    ok <- is.finite(value)
    signed <- (b$right[ok]-b$left[ok])/sum(b$right[ok]+b$left[ok])
    difference <- sum(signed*value[ok])
    balanced <- field %in% c(terms,extra)
    if (balanced && abs(difference)>=1e-6) stop("Imbalance ",field," ",difference)
    data.table(scope=scope,region=band,field=field,balanced=balanced,n=sum(ok),difference=difference)
  }))
  fit
}
fits <- parallel::mclapply(seq_len(nrow(plans)),adjust_sides,mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop("Plan ",bad[1L]," ",fits[[bad[1L]]])
combined <- save_orientations(fits,"side_adjusted")
diagnostics <- rbindlist(lapply(fits,"[[","variables"))
groups <- combined$support[,.(selected=first(used),n_sites=first(n_sites),supported=sum(supported),tried=.N,
       ess_l=mean(ess_left),ess_r=mean(ess_right),k36_pick=mean(score),k36_held=mean(holdout),
       me3_adult=mean(adult),me3_p12=mean(early)),by=.(scope,region)]
print(groups[region=="outer",.(scope,selected,supported,k36_held,me3_adult)])
write_precise(diagnostics,file.path(out,"side_adjusted_variables.tsv"))
write_precise(groups,file.path(out,"side_adjusted_groups.tsv"))
cat("Saved",nrow(groups),"alternative adjustment groups in",out,"\n")
