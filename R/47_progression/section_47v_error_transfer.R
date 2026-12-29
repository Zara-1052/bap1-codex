# 47_progression/section_47v_error_transfer.R
# If the control errors transferred unchanged to tissue, how large an
# apparent genotype difference would they generate?
# Unit: regional percentages in a single library.
# Inputs: 47u controls and 47d observed panels.
# Outputs: 47_progression/tables/{calibration,calibration_sample}.tsv.gz,
# calibration_matrices.rds and calibration_example.tsv. Working directory: research/R
# Rscript 47_progression/section_47v_error_transfer.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("47_progression/measurements.R")
tables <- "47_progression/tables"
folder <- "47_progression/measurements"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
p <- readRDS(file.path(tables,"calibration_rates.rds"))
variants <- c("junction","raw_dqs","direct","ignore_puc")
panels <- c("genes","long","grid","atac_gain","atac_loss","ub_gain","ub_loss","ring_gain","ring_loss")
data.table::setDTthreads(1L)

# 1. Each row describes what a true M, H or U control molecule might
# be called. Missed H calls have no known split. Assign none or all
# of the missed fraction to M to bracket the assumption.
response_matrix <- function(library,variant,h_to_m) {
  x <- library
  if (x$stage=="adult" && variant %in% c("junction","direct")) {
    x$U_to_M <- x$Ufiltered_to_M
    x$U_to_H <- x$Ufiltered_to_H
  }
  if (x$stage=="adult" && variant=="direct") {
    x$M_to_M <- x$Mraw_to_M
    x$M_to_H <- x$Mraw_to_H
  }
  if (variant=="ignore_puc") x$U_to_M <- x$U_to_H <- 0
  typed <- rbind(M=c(x$M_to_M,x$M_to_H),H=c(h_to_m*(1-x$H_to_H),x$H_to_H),U=c(x$U_to_M,x$U_to_H))
  colnames(typed) <- c("mc","hmc")
  q <- cbind(typed,remaining=1-rowSums(typed))
  stopifnot(all(is.finite(q)),min(typed)>=0,min(q)>= -1e-6,kappa(q,exact=TRUE)<1.2)
  q
}
matrices <- list()
for (variant in variants) for (hm in 0:1) {
  matrices[[paste(variant,hm)]] <- setNames(lapply(1:16,function(i)
    response_matrix(p[i,],variant,hm)),p$sample_id)
}
saveRDS(matrices,file.path(tables,"calibration_matrices.rds"))
print(matrices[["junction 0"]][[13]])

# 2. Give all pools at the same age the same starting mixture. Apply
# their separate responses to that mixture and subtract its starting
# values. Only the response matrix can produce a genotype difference.
# Then ask the inverse question, retaining even out-of-range estimates.
transfer <- function(m,h,common,q) {
  measured <- cbind(m,h,100-(m+h))
  adjusted <- t(solve(t(q),t(measured)))
  if (max(abs(adjusted %*% q-measured))>1e-6) stop("Failed response reconstruction")
  errors <- cbind(common,100-rowSums(common)) %*% q[,1:2]-common
  list(errors=errors,inverse=adjusted,outside=rowSums(adjusted<0 | adjusted>100)>0)
}
coding <- readRDS(file.path(folder,"genes.rds"))
example <- which(coding$regions$name=="Xkr4" & coding$populations$genes)
example_pools <- list()
for (j in 1:16) {
  same <- p$stage==p$stage[j]
  m <- coding$mc[example,]
  h <- coding$hmc[example,]
  common <- cbind(mean(m[same]),mean(h[same]))
  trial <- transfer(m[j],h[j],common,matrices[["junction 0"]][[j]])
  example_pools[[j]] <- data.frame(id=coding$regions$id[example],sample=p$sample_id[j],mc=m[j],hmc=h[j],
      expected_mc=trial$errors[1,1],expected_hmc=trial$errors[1,2],inverse_mc=trial$inverse[1,1],
      inverse_hmc=trial$inverse[1,2],outside=trial$outside,row.names=NULL)
}
print(head(bind_rows(example_pools)))
write_precise(bind_rows(example_pools),file.path(tables,"calibration_example.tsv"))

# 3. Compare variability as well as the average effect. A small
# uniform error can influence a mean without explaining regional order.
spread <- function(x) sqrt(mean((x-mean(x))^2))
compare <- function(raw,predicted,inverted) {
  data.frame(raw_mean=mean(raw),expected_mean=mean(predicted),inverse_mean=mean(inverted),
    raw_sd=spread(raw),expected_sd=spread(predicted),inverse_sd=spread(inverted),
    sd_ratio=spread(predicted)/spread(raw),rho=cor(raw,inverted,method="spearman"),
    n_positive=sum(raw>0),positive_after_inversion=sum(inverted>0),
    prediction_q2=1-mean((raw-predicted)^2)/mean((raw-mean(raw))^2))
}
assess <- function(panel,m,h,variant,h_to_m) {
  stopifnot(identical(colnames(m),p$sample_id))
  expected <- inverse <- list(mc=m,hmc=h)
  responses <- matrices[[paste(variant,h_to_m)]]
  by_age <- lapply(list(P12=1:8,adult=9:16),function(i) cbind(rowMeans(m[,i]),rowMeans(h[,i])))
  samples <- rows <- list()
  key <- data.frame(panel,variant,h_to_m,n=nrow(m))
  for (j in 1:16) {
    value <- transfer(m[,j],h[,j],by_age[[p$stage[j]]],responses[[j]])
    expected$mc[,j] <- value$errors[,1]
    expected$hmc[,j] <- value$errors[,2]
    inverse$mc[,j] <- value$inverse[,1]
    inverse$hmc[,j] <- value$inverse[,2]
    samples[[j]] <- data.frame(key,sample=p$sample_id[j],outside_simplex=sum(value$outside),
      mean_M=mean(inverse$mc[,j]),mean_H=mean(inverse$hmc[,j]),actual_M=mean(m[,j]),actual_H=mean(h[,j]))
  }
  observed <- list(mc=m,hmc=h,total=m+h)
  inverse$total <- inverse$mc+inverse$hmc
  expected$total <- expected$mc+expected$hmc
  for (metric in names(observed)) {
    x <- age_contrasts(observed[[metric]])
    y <- age_contrasts(expected[[metric]])
    z <- age_contrasts(inverse[[metric]])
    for (test in c("y","a","interaction","B1","B2","batch"))
      rows[[paste(metric,test)]] <- data.frame(key,metric,test,compare(x[[test]],y[[test]],z[[test]]))
  }
  list(summary=bind_rows(rows),sample=bind_rows(samples))
}

# 4. The fitted fractions are a sensitivity exercise. Keep the observed
# measurements for every other analysis, even when the inverse is valid.
one_panel <- function(panel) {
  name <- sub("_.*","",panel)
  x <- readRDS(file.path(folder,paste0(name,".rds")))
  observed <- get_dna(x,panel,"mc")
  group <- list()
  for (variant in variants) for (hm in 0:1)
    group[[paste(variant,hm)]] <- assess(panel,observed$value,observed$companion,variant,hm)
  cat(panel,nrow(observed$value),"loci\n")
  group
}
groups <- parallel::mclapply(panels,one_panel,mc.cores=workers,mc.preschedule=FALSE)
if (any(!vapply(groups,is.list,TRUE))) stop("A calibration panel failed")
pieces <- do.call(c,groups)
observations <- bind_rows(lapply(pieces,"[[","summary"))
samples <- bind_rows(lapply(pieces,"[[","sample"))
print(observations %>% filter(panel %in% c("genes","long","grid"),metric=="hmc",test %in% c("a","y"),
                    variant=="junction",h_to_m==0) %>%
      dplyr::select(panel,test,n,raw_mean,expected_mean,inverse_mean,raw_sd,expected_sd,rho))
saveRDS(list(outcomes=observations,diagnostics=samples),file.path(tables,"calibration.rds"))
write_precise(observations,file.path(tables,"calibration.tsv.gz"),10)
write_precise(samples,file.path(tables,"calibration_sample.tsv.gz"),10)
cat("Control sensitivity summaries and sample diagnostics in",tables,"\n")
