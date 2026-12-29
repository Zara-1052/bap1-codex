# 29_me1_prediction/section_29mp06_independent_pairs.R
# Can the high and low H3K27me1 positions be recovered without their fitted model?
# Unit    one pair of interior blocks per gene and one independently measured library contrast
# Inputs  29mp05 interior positions, 29c12 library counts and 29c16–18 paired outcomes
# Outputs 29_me1_prediction/tables/ pair IDs, library values and me1_validation region effects
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp06_independent_pairs.R

library(data.table)
setDTthreads(1L)
source("29_me1_prediction/assay_inputs.R")
out <- prediction_root
positions <- fread(file.path(out,"restored_length.tsv.gz"))
assays <- c("me1","adult","early","ac","ub")
panels <- list()
for (mark in assays) {
  root <- coding_path(mark)
  meta <- fread(file.path(root,paste0("coding_",mark,"_libraries.tsv")),colClasses=list(character="collection"))
  data <- fread(file.path(root,paste0("me1_blocks_",mark,"_counts.tsv.gz")))[mode=="map30"]
  use <- data[match(positions$block,block)]
  stopifnot(identical(use$id,positions$id),all(use$bp==positions$bp))
  panels[[mark]] <- list(meta=meta,counts=as.matrix(use[,meta$key,with=FALSE]))
}

# 29mp06.1  Rank the positions in raw counts with a half-count offset ----
# Width cancels in each within-position contrast. Library
# depths add a constant to all blocks in the same assignment.
# Resolve tied extremes toward the earliest transcriptional block.
pairs <- list()
for (nomination in names(halves)) {
  i <- halves[[nomination]][1:2]
  m <- panels$me1$counts
  d <- round(rowMeans(log2(m[,i+4L]+.5))-rowMeans(log2(m[,i]+.5)),10)
  ids <- split(seq_along(d),positions$id)
  h <- vapply(ids,function(j)j[which.max(d[j])],1L)
  l <- vapply(ids,function(j)j[which.min(d[j])],1L)
  stopifnot(all(h!=l),all(positions$id[h]==positions$id[l]))
  pairs[[nomination]] <- data.table(id=positions$id[h],high=positions$block[h],low=positions$block[l],
                high_row=h,low_row=l,high_change=d[h],low_change=d[l],choice=nomination)
}
print(head(pairs$A))
write_precise(rbindlist(pairs),file.path(out,"independent_pairs.tsv.gz"))

# 29mp06.2  Recover the density ratio using all retained bases ----
# When me1 defines the pair, restrict its outcome to the
# opposite half. Library depth cancels within the ratio.
samples <- list()
for (phase in c("initial","all")) {
  root <- if (phase=="initial") study_tables else file.path(study_tables,"extension")
  prefix <- file.path(root,paste0("me1_within_",phase,"_"))
  w <- fread(paste0(prefix,"weights.tsv.gz"))[mode=="map30" & area=="internal" & match=="equal"]
  effects <- fread(paste0(prefix,"effects.tsv"),dec=".")[mode=="map30" & area=="internal" &
                                      match=="equal" & measure=="ratio"]
  tests <- list()
  for (label in names(pairs)) {
    select <- pairs[[label]]
    prior <- w[nomination==label][match(select$id,id)]
    stopifnot(identical(prior$id,select$id),all(prior$high==select$high),all(prior$low==select$low))
    for (mark in c(initial_marks,if (phase=="all") "ub")) {
      panel <- panels[[mark]]
      keep <- if (mark=="me1") halves[[opposite[[label]]]] else seq_len(nrow(panel$meta))
      s <- panel$meta[keep]
      x <- panel$counts[,keep]/positions$bp
      ratio <- log2(colMeans(x[select$high_row,])/colMeans(x[select$low_row,]))
      design <- data.frame(arm=as.integer(s$condition=="mut"))
      if (uniqueN(s$collection)>1L) design$date <- factor(s$collection)
      if (uniqueN(s$sex)>1L) design$sex <- factor(s$sex)
      fit <- lm(ratio~.,data=design)
      estimate <- unname(coef(fit)["arm"])
      ci <- confint(fit,"arm")
      expected <- effects[nomination==label & readout==mark]
      error <- max(abs(c(estimate,ci)-unlist(expected[,.(estimate,low,high)])))
      stopifnot(nrow(expected)==1L,error<1e-7)
      tests[[length(tests)+1L]] <- data.table(nomination=label,mark,genes=nrow(select),estimate,
                             low=ci[1L],high=ci[2L],max_error=error)
      samples[[length(samples)+1L]] <- cbind(phase=phase,nomination=label,mark=mark,
                             s[,.(key,collection,condition,sex)],ratio=ratio)
    }
  }
  table <- rbindlist(tests)
  print(table)
  write_precise(table,file.path(out,paste0("me1_validation_",phase,"_regions.tsv")))
}
write_precise(rbindlist(samples),file.path(out,"independent_pair_signals.tsv"))
cat("Saved both independent block selections in",out,"\n")
