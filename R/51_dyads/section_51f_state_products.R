# 51_dyads/section_51f_state_products.R
# Can a single set of relative state changes explain the behavior of
# the two modifications at centers and flanks?
# Unit: paired measurements at the same CpG in distinct pools.
# Inputs: 51c pooled moments, 51e independently computed H/M products.
# Outputs: 51_dyads/tables/state_{ratios,transfer,pairs}.tsv and
# state_example.rds. Working directory: research/R
# Rscript 51_dyads/section_51f_state_products.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("51_dyads/contrasts.R")
source("51_dyads/relative.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
sites <- paired_windows(get_all_moments(file.path(tables,"pooled_moments.rds")))
units <- c("U","M","H","S")
relations <- list(M_U=c("M","U"),H_U=c("H","U"),H_M=c("H","M"),S_U=c("S","U"))

# 1. S denotes classified M plus H. Its complement U includes
# unclassified modification. An affine transformation of the stored
# M,H products yields the same-site products for U, M, H and S.
state_products <- function(x) {
  map <- rbind(U=c(-1,-1),M=c(1,0),H=c(0,1),S=c(1,1))
  transform <- kronecker(diag(16),map)
  base <- rep(c(100,0,0,0),16)
  matrix_by_drop <- vapply(seq_len(20),function(k) {
    mean <- drop(transform %*% x$means[k,])
    out <- transform %*% x$gram$site[,,k] %*% t(transform)+
              outer(mean,base)+outer(base,mean)+outer(base,base)
    # Multiplying by U+M+H in any one pool recovers the other mean.
    margins <- out %*% kronecker(diag(16),matrix(c(1,1,1,0),ncol=1))/100
    stopifnot(max(abs(margins-(mean+base)))<1e-6)
    out
  },matrix(0,64,64))
  matrix_by_drop
}
pair_mean <- function(F,a,b) {
  stopifnot(!length(intersect(a,b)))
  indices <- function(i) as.vector(outer(1:4,4L*(i-1L),"+"))
  z <- F[indices(a),indices(b),,drop=FALSE]
  dim(z) <- c(4,length(a),4,length(b),dim(F)[3])
  p <- apply(z,c(1,3,5),mean)
  dimnames(p) <- list(units,units,NULL)
  p
}
example <- state_products(sites$atac_loss$core)
adult <- pair_mean(example,9:12,13:16)
print(adult[,,1])
saveRDS(adult,file.path(tables,"state_example.rds"))

# 2. The row is the control state, the column the test state.
# A positive H/M log ratio means control M × test H exceeds control H
# × test M. Independent odds for U, M and H would close the cycle.
ratios <- function(x) {
  o <- lapply(relations,function(keys) {
    a <- x[keys[2],keys[1],]
    b <- x[keys[1],keys[2],]
    stopifnot(min(a,b)>0)
    log2(a/b)
  })
  o$cycle <- o$H_U-o$M_U-o$H_M
  o
}
print(vapply(ratios(adult),function(x) x[1],0))
observed <- function(x) {
  delta <- lapply(units,function(state)
       (colSums(x[1:3,state,,drop=FALSE],dims=2)-colSums(x[state,1:3,,drop=FALSE],dims=2))/100)
  names(delta) <- units
  stopifnot(max(abs(delta$U+delta$M+delta$H))<1e-7)
  delta
}

# 3. Supply flank odds and an unsigned exposure measured at the
# center. An odds ratio r implies a directional fraction (r-1)/(r+1).
# The restricted model infers the H/M shift from the other two ratios.
transfer <- function(x,r,model) {
  if (model=="three_states") r$H_M <- r$H_U-r$M_U
  signed <- function(label) {
    state <- relations[[label]]
    ratio <- 2^r[[label]]
    exposure <- (x[state[1],state[2],]+x[state[2],state[1],])/100
    (ratio-1)/(ratio+1)*exposure
  }
  hu <- signed("H_U")
  mu <- signed("M_U")
  hm <- signed("H_M")
  if (model=="separate") return(list(S=signed("S_U"),from_H_M=hm))
  list(M=mu-hm,H=hu+hm,S=mu+hu,from_H_U=hu,from_M_U=mu,from_H_M=hm)
}
summarize_metrics <- function(x) interval_row(do.call(cbind,x))
measured <- observed(adult)
reconstructed <- transfer(adult,ratios(adult),"unrestricted")
print(rbind(measured=vapply(measured[c("M","H","S")],function(x) x[1],0),
            reconstructed=vapply(reconstructed[c("M","H","S")],function(x) x[1],0)))

# 4. The unrestricted reconstruction must agree within each window.
# A different test transfers flank odds from a separate adult batch.
records <- pairs_out <- estimates <- list()
for (panel in names(sites)) {
  matrices <- lapply(sites[[panel]],state_products)
  for (stage in names(comparisons)) {
    arms <- comparisons[[stage]]
    relative <- list()
    for (position in c("core","flank")) {
      product <- pair_mean(matrices[[position]],arms[[1]],arms[[2]])
      shift <- ratios(product)
      relative[[position]] <- shift
      change <- observed(product)
      restored <- transfer(product,shift,"unrestricted")
      for (k in c("M","H","S")) stopifnot(max(abs(restored[[k]]-change[[k]]))<1e-8)
      measures <- c(shift,change[c("M","H","S")],restored[startsWith(names(restored),"from")])
      records[[length(records)+1L]] <- data.frame(panel,stage,position,summarize_metrics(measures))
    }
    gap <- Map("-",relative$core,relative$flank)
    records[[length(records)+1L]] <- data.frame(panel,stage,position="gap",summarize_metrics(gap))
  }
  for (i in 9:12) {
    core <- ratios(pair_mean(matrices$core[,,1,drop=FALSE],i,i+4L))
    flank <- ratios(pair_mean(matrices$flank[,,1,drop=FALSE],i,i+4L))
    record <- data.frame(panel,first=pools$sample_id[i],second=pools$sample_id[i+4])
    for (measure in names(core)) {
      record[[paste0(measure,"_flank")]] <- flank[[measure]]
      record[[paste0(measure,"_core")]] <- core[[measure]]
      record[[paste0(measure,"_gap")]] <- core[[measure]]-flank[[measure]]
    }
    pairs_out[[length(pairs_out)+1L]] <- record
  }
  for (train in 1:2) {
    first <- c(8,10)+train
    second <- c(8,10)+3-train
    offset <- ratios(pair_mean(matrices$flank,first,first+4))
    center <- pair_mean(matrices$core,second,second+4)
    y <- observed(center)
    for (model in c("unrestricted","three_states","separate")) {
      implied <- transfer(center,offset,model)
      residual <- list()
      for (key in intersect(c("M","H","S"),names(implied)))
        residual[[paste0("err_",key)]] <- y[[key]]-implied[[key]]
      estimates[[length(estimates)+1L]] <- data.frame(panel,train,test=3-train,model,
        summarize_metrics(implied),summarize_metrics(residual),
        observed_M=y$M[1],observed_H=y$H[1],observed_S=y$S[1])
    }
  }
}
result <- bind_rows(records)
old <- read.delim(file.path(tables,"odds.tsv"))
joined <- inner_join(result,old,by=c("panel","position"="window","stage"="contrast"),relationship="one-to-one")
stopifnot(nrow(joined)==8*length(sites),max(abs(joined$H_M-joined$logOR))<1e-8)
print(filter(result,stage=="adult",panel %in% c("atac_gain","atac_loss","ub_gain")) %>%
       dplyr::select(panel,position,M_U,H_U,H_M,S_U,cycle,M,H,S))
write_precise(result,file.path(tables,"state_ratios.tsv"),11)
write_precise(bind_rows(estimates),file.path(tables,"state_transfer.tsv"),11)
write_precise(bind_rows(pairs_out),file.path(tables,"state_pairs.tsv"),11)
cat("Contrasts, component ratios and held-out discrepancies in",tables,"\n")
