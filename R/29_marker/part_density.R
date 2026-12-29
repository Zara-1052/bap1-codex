# 29_marker/part_density.R
# Use the same upper and lower weights at every position within a
# matched region. Estimate genotype variation in documented strata.
source("29_marker/marker_balance.R")
source("29_coding/block_tests.R")
areas <- c("promoter","interior","whole")

# Read the counts and depth definitions from 29m10 and 29c12.
# Four controls but only three mutants were available for H3K4me3.
# Its first control has no corresponding sex and collection in mutants.
part_panel <- function(sites,tag) {
  coding <- "29_coding/tables"
  folder <- "29_marker/tables"
  if (tag=="ub") {
    coding <- file.path(coding,"extension")
    folder <- "29_marker/extension"
  }
  prefix <- file.path(folder,paste0("marker_parts_",tag,"_"))
  counts <- fread(paste0(prefix,"counts.tsv.gz"))
  receipts <- fread(paste0(prefix,"checks.tsv"))
  meta <- fread(file.path(coding,paste0("coding_",tag,"_libraries.tsv")))
  stopifnot(identical(meta$key,receipts$key),identical(receipts$sha256,meta$sha256))
  for (method in c("map30","unique")) stopifnot(all(receipts[[method]]==meta[[method]]))
  if (tag=="k4") meta <- meta[-1L]
  n <- nrow(meta)%/%2L
  stopifnot(identical(meta$condition,rep(c("ctrl","mut"),each=n)),
    identical(head(meta$sex,n),tail(meta$sex,n)),identical(head(meta$collection,n),tail(meta$collection,n)))
  density <- list()
  for (method in c("map30","unique")) {
    measurements <- list()
    for (position in c("promoter","terminal","interior")) {
      selected <- counts[mode==method & area==position]
      stopifnot(identical(selected$id,sites$id),all(selected$bp==sites[[paste0(position,"_bp")]]))
      measurements[[position]] <- as.matrix(selected[,meta$key,with=FALSE])
    }
    measurements$whole <- measurements$promoter+measurements$terminal+measurements$interior
    depth <- meta[[method]]
    stopifnot(min(measurements$whole)>=0L,all(colSums(measurements$whole)<=depth))
    density[[method]] <- list()
    for (position in areas) {
      width <- if (position=="whole") sites$gene_bp else sites[[paste0(position,"_bp")]]
      y <- measurements[[position]]
      stopifnot(!any(y[width==0,,drop=FALSE]!=0))
      # Density per million fragments per kb. A missing part is outside
      # the positional comparisons. Preserve missing values explicitly.
      scaled <- sweep(y,2L,depth,"/")*1e9/pmax(width,1)
      scaled[width==0,] <- NA_real_
      rownames(scaled) <- sites$id
      density[[method]][[position]] <- scaled
    }
  }
  list(meta=meta,design=library_design(meta),density=density)
}

# For one library contrast compare conditions after collection and
# sex adjustment, where the latter is estimable. The balanced rosters
# make the estimated genotype effect the unpaired difference in means.
part_intervals <- function(v,boot,panel) {
  stopifnot(all(is.finite(v)),all(is.finite(boot)))
  meta <- panel$meta
  by_group <- rbindlist(lapply(c("ctrl","mut"),function(gt) {
    use <- meta$condition==gt
    observations <- v[use]
    interval <- paired_limits(observations)
    genome <- probability_limits(rowMeans(boot[,use,drop=FALSE]))
    data.table(group=gt,estimate=mean(observations),low=interval[1L],high=interval[2L],
      n=sum(use),chr_low=genome[1L],chr_high=genome[2L],minimum=min(observations),maximum=max(observations))
  }))
  X <- panel$design
  fit <- lm.fit(X,v)
  ctrl <- v[meta$condition=="ctrl"]
  mut <- v[meta$condition=="mut"]
  change <- mean(mut-ctrl)
  variance <- solve(crossprod(X))[ncol(X),ncol(X)]*sum(fit$residuals^2)/fit$df.residual
  stopifnot(variance>0,abs(tail(fit$coefficients,1)-change)<1e-8)
  half <- qt(.975,fit$df.residual)*sqrt(variance)
  genome <- probability_limits(group_change(boot))
  interaction <- data.table(group="mutant_minus_control",estimate=change,low=change-half,
    high=change+half,n=length(v),chr_low=genome[1L],chr_high=genome[2L],
    minimum=min(mut)-max(ctrl),maximum=max(mut)-min(ctrl))
  rbind(by_group,interaction)
}

# First compare response classes separately at each position. An
# interior-minus-promoter effect can also be obtained by contrasting
# the two within-class ratios. Confirm this identity on every draw.
contrast_parts <- function(pair,panel,method,draws) {
  meta <- panel$meta
  chrom <- pair$x$chrom
  h <- pair$w[,1L]
  l <- pair$w[,2L]
  y <- lapply(panel$density[[method]],function(x) x[pair$index,,drop=FALSE])
  estimate <- simulated <- libraries <- list()
  for (where in areas) {
    stopifnot(identical(rownames(y[[where]]),pair$x$id))
    z <- population_contrast(y[[where]],h,l,chrom,draws,"ratio")
    estimate[[where]] <- z$value
    simulated[[where]] <- z$boot
    sample <- meta[,.(key,group=condition,collection)]
    sample[,level_first:=as.numeric(crossprod(h,y[[where]]))]
    sample[,level_other:=as.numeric(crossprod(l,y[[where]]))]
    sample[,contrast:=z$value]
    sample[,area:=where]
    libraries[[where]] <- sample
  }
  estimate$interior_minus_promoter <- estimate$interior-estimate$promoter
  simulated$interior_minus_promoter <- simulated$interior-simulated$promoter
  for (arm in c("first","other")) {
    w <- if (arm=="first") h else l
    label <- paste0(arm,"_interior_over_promoter")
    estimate[[label]] <- log2(as.numeric(crossprod(w,y$interior)/crossprod(w,y$promoter)))
    simulated[[label]] <- log2(chromosome_totals(y$interior*w,chrom,draws)/
                              chromosome_totals(y$promoter*w,chrom,draws))
  }
  for (v in list(estimate,simulated)) {
    equivalent <- v$first_interior_over_promoter-v$other_interior_over_promoter
    stopifnot(max(abs(v$interior_minus_promoter-equivalent))<1e-8)
  }
  effects <- lapply(names(estimate),function(label) {
    cbind(area=label,part_intervals(estimate[[label]],simulated[[label]],panel))
  })
  list(effects=rbindlist(effects),libraries=rbindlist(libraries))
}
