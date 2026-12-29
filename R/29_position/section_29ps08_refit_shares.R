# 29_position/section_29ps08_refit_shares.R
# Can the fractional responses and their intervals be recovered from raw counts divided only by width?
# Unit    one gene assignment, sample-level share and genotype or normal-age effect
# Inputs  29c08 retained widths, 29c12 library counts, 29ps03–06 weights, constraints and responses
# Outputs 29_position/tables/ pair_verify independent outcomes and confidence limits
# From research/R in mariner_env run
# Rscript 29_position/section_29ps08_refit_shares.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_position/tables"
coding <- "29_coding/tables"
blocks <- fread(file.path(coding,"me1_blocks_positions.tsv.gz"))
error <- function(a,b) {
  stopifnot(length(a)==length(b),length(a)>0L,all(is.finite(a)),all(is.finite(b)))
  largest <- max(abs(a-b))
  if (largest>1e-8) stop("Difference ",largest," at row ",which.max(abs(a-b)))
  largest
}
# 29ps08.1  Fit collection and genotype with a sex term only if estimable ----
# This independent parameterization uses an intercept and
# explicit categorical effects. Each sample supplies one row.
refit_share <- function(d) {
  d[,group:=as.integer(condition!=condition[1L])]
  terms <- "group"
  if (uniqueN(d$collection)>1L) terms <- c("collection",terms)
  if (uniqueN(d$sex)>1L) {
    design <- model.matrix(reformulate(c(terms,"sex")),d)
    if (qr(design)$rank==ncol(design)) terms <- c(terms,"sex")
  }
  fit <- lm(reformulate(terms,response="level"),d)
  interval <- confint(fit,"group")
  data.table(estimate=unname(coef(fit)["group"]),low=interval[1,1],high=interval[1,2],df=df.residual(fit))
}

# 29ps08.2  Library depth cancels inside each same-sample share ----
# Divide both counts by their own retained width. Use 50%
# when neither side contains an assigned fragment.
for (stage in c("initial","all")) {
  prefix <- file.path(out,paste0("pair_shares_",stage,"_"))
  pairs <- fread(paste0(prefix,"positions.tsv.gz"),dec=".")
  genes <- fread(paste0(prefix,"genes.tsv.gz"),dec=".")
  support <- fread(paste0(prefix,"support.tsv.gz"),dec=".")
  reported <- fread(paste0(prefix,"effects.tsv"),dec=".")[zero=="half" & comparison=="position"]
  samples <- fread(paste0(prefix,"library.tsv.gz"),dec=".")[zero=="half"]
  checks <- fread(paste0(prefix,"constraints.tsv.gz"),dec=".")
  h <- match(pairs$high,blocks$block)
  l <- match(pairs$low,blocks$block)
  stopifnot(identical(blocks$id[h],pairs$gene),identical(blocks$id[l],pairs$gene))
  estimates <- list()
  markers <- c("early","adult","ac","me1",if (stage=="all") c("normal","ub"))
  for (assay in markers) {
    folder <- if (assay=="ub") file.path(coding,"extension") else coding
    x <- fread(file.path(folder,paste0("me1_blocks_",assay,"_counts.tsv.gz")))[mode=="map30"]
    meta <- fread(file.path(folder,paste0("coding_",assay,"_libraries.tsv")),colClasses=list(character="collection"))
    stopifnot(all(x$block==blocks$block),all(x$bp==blocks$bp))
    signal <- as.matrix(x[,meta$key,with=FALSE])/x$bp
    total <- signal[h,]+signal[l,]
    percent <- signal[h,]/total
    percent[total==0] <- .5
    percent <- 100*percent
    for (setting_name in unique(support$setting)) {
      w <- pairs[[setting_name]]/36
      stopifnot(abs(sum(w)-1)<1e-8)
      score <- colSums(w*percent)
      forced <- checks[setting==setting_name & marker==assay]
      if (nrow(forced)) {
        current <- score[forced$key]
        stopifnot(max(abs(current-50))<1e-8)
        error(current,forced$average)
      }
      actual <- samples[setting==setting_name & outcome==assay]
      if (!nrow(actual)) next
      selected <- match(actual$sample,meta$key)
      d <- meta[selected]
      d[,level:=score[selected]]
      e <- error(d$level,actual$share)
      estimate <- refit_share(d)
      expected <- reported[setting==setting_name & outcome==assay]
      stopifnot(nrow(expected)==1L)
      e1 <- error(estimate$estimate,expected$estimate)
      e2 <- error(c(estimate$low,estimate$high),c(expected$low,expected$high))
      estimates[[length(estimates)+1L]] <- cbind(marker=assay,setting=setting_name,n=nrow(d),
                                                   estimate,maximum_error=max(e,e1,e2))

      # 29ps08.3  Check the weighted preferences within each gene ----
      if (setting_name=="sequence_none_raw" && assay %in% c("early","adult","ac","me1")) {
        mass <- rowsum(w,pairs$gene)
        means <- rowsum(w*percent,pairs$gene)/as.vector(mass)
        change <- rowMeans(means[,d$condition=="mut"])-rowMeans(means[,d$condition=="ctrl"])
        error(change[genes$id],genes[[assay]])
        error(mass[genes$id,1L],genes$weight)
      }
    }
  }
  record <- rbindlist(estimates)
  stopifnot(nrow(record)==reported[outcome!="adult_minus_early",.N])
  output <- file.path(out,paste0("pair_verify_",stage,"_"))
  write_precise(record,paste0(output,"intervals.tsv"))
  write_precise(record[,!"low"][,!"high"],paste0(output,"out.tsv"))
  cat(stage,nrow(record),"direct refits. Maximum error",max(record$maximum_error),"\n")
}
cat("Saved direct share estimates and intervals in",out,"\n")
