# 55_regulatory/shared_coverage.R
# Independent re-read of the EM release. The depth checks use the
# rounded percentages, unlike the integer-count comparison in 55i.
source("55_regulatory/dyad_audit.R")
shared_positions <- function(x,libraries,archive) {
  targets <- readRDS("56_direction/tables/em_panel.rds")
  cross <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
  samples <- vapply(libraries$sample_id[9:16],function(id) {
    selected <- cross$em_sample[cross$sample==id]
    stopifnot(length(selected)==3L,length(unique(selected))==1L)
    selected[1L]
  },"")
  n <- freq <- array(0,c(nrow(targets),8,2))
  for (j in 1:8) {
    con <- unz(archive,paste0(samples[j],".bin"),"rb")
    bytes <- readBin(con,what="raw",n=12L*nrow(targets)+1L)
    close(con)
    stopifnot(length(bytes)==12L*nrow(targets))
    v <- matrix(as.integer(bytes),nrow=6)
    stopifnot(max(v[3:4, ])==0)
    n[,j, ] <- matrix(v[1, ]+256*v[2, ],ncol=2,byrow=TRUE)
    freq[,j, ] <- matrix(v[5, ]+256*v[6, ],ncol=2,byrow=TRUE)
  }
  key <- match(targets$chrom,autosomes)*1e9+targets$pos0
  i <- match(x$chrom*1e9+x$pos,key)
  enough <- rowSums(n<3)==0
  take <- which(!is.na(i) & targets$tail[i] & enough[i])
  depth <- n[i[take], , ]
  f <- freq[i[take], , ]
  modified <- round(depth*f/10000)
  stopifnot(max(depth)<10000,max(abs(10000*modified/depth-f))<=.5000001)
  # Strand percentages get equal weight. For the count-ratio sensitivity
  # retain sums over strands separately from the reported fractions.
  list(take=take,site=x$site[take],samples=samples,
       n=depth[, ,1]+depth[, ,2],m=modified[, ,1]+modified[, ,2],
       percent=(f[, ,1]+f[, ,2])/200)
}
# Return the mean within each represented physical window, preserving
# the zero-based ID as the row key. Partial rank mass is renormalized.
site_means <- function(y,site,weight=rep(1,length(site))) {
  keep <- weight>0
  sum <- rowsum(cbind(weight,weight*y)[keep, ,drop=FALSE],site[keep])
  sum[,-1,drop=FALSE]/sum[,1]
}
represented_windows <- function(means,weights,windows) {
  i <- match(weights$site,as.integer(rownames(means)))
  eligible <- which(!is.na(i))
  w <- weights[eligible, ]
  label <- match(w$site,windows$site)
  stopifnot(!anyNA(label),!anyDuplicated(label),all(w$case==windows$flag_both[label]))
  list(weights=w,chrom=windows$chrom[label],values=means[i[eligible], ,drop=FALSE])
}
# Omissions renormalize inside an arm. No propensity models are refit.
window_summary <- function(eligible,group) {
  i <- which(eligible$weights$case==(group=="KR"))
  mass <- eligible$weights$weight[i]
  y <- eligible$values[i, ,drop=FALSE]
  chr <- match(eligible$chrom[i],autosomes)
  stopifnot(length(unique(chr))==19L,all(is.finite(y)))
  totals <- jack_totals(rowsum(cbind(mass,mass*y),chr))
  list(windows=length(i),ess=sum(mass)^2/sum(mass^2),mass=sum(mass),
       ids=eligible$weights$site[i],values=totals[,-1,drop=FALSE]/totals[,1])
}
