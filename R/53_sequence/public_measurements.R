# 53_sequence/public_measurements.R
# Site-specific laboratory grid to original retained mouse measurements.
# Return nonconverted percentages and coverage in the same order.
he_dyads <- function(chr,index,meta=read.delim("45_acquisition/tables/TAB_sources.tsv")) {
  stopifnot(identical(meta$assay,rep(c("WGBS","TAB","TAB"),4)),
            identical(meta$technical,rep(0:2,4)),all(meta$assembly=="mm9"))
  raw <- lapply(meta$gsm,function(gsm)
    readRDS(file.path("45_acquisition/tab",gsm,paste0(chr,".rds")))[index, ,drop=FALSE])
  assays <- list()
  for (j in seq(1L,12L,3L)) {
    stopifnot(length(unique(meta$week[j+0:2]))==1L,length(unique(meta$rep[j+0:2]))==1L)
    assays[[length(assays)+1L]] <- raw[[j]]
    assays[[length(assays)+1L]] <- raw[[j+1L]]+raw[[j+2L]]
  }
  m <- vapply(assays,function(y) y[,1],integer(length(index)))
  n <- vapply(assays,function(y) y[,2],integer(length(index)))
  stopifnot(min(n,m)>=0,all(m<=n),all(colSums(Reduce("+",raw))==c(sum(m),sum(n))))
  value <- 100*m/n
  value[n==0] <- NA_real_
  colnames(value) <- colnames(n) <- c("W7_1","T7_1","W7_2","T7_2","W79_1","T79_1","W79_2","T79_2")
  list(value=value,depth=n)
}

# The published Li and Gu sources use different coordinate systems
# and measurement types. Keep counts and reported per mille separate.
li_samples <- paste0("GSM",c(6346236:6346239,5050891:5050898))
gu_samples <- paste0("GSM",5683981:5683988)
validate_li_gu <- function() {
  li <- read.delim("46_ring_dna/tables/li_counts.tsv")
  gu <- read.delim("46_ring_dna/tables/gu_checks.tsv")[1:8, ]
  series <- c("P39_Control","P39_Dnmt3a_cKO","P0_Control","P0_Dnmt3a_cKO")
  titles <- paste0("MethylC-seq_",rep(series,c(2,2,6,2)),"_rep",sequence(c(2,2,6,2)))
  stopifnot(identical(li$gsm,li_samples),identical(li$sample,titles),identical(gu$gsm,gu_samples),
        all(gu$assembly=="mm9"),all(gu$title==paste0(rep(c("WT","3a1KO","3a2KO","3a1dN"),each=2),
                                                        "_Neuron nuclei_Me_",rep(1:2,4))))
  invisible(TRUE)
}
li_dyads <- function(chr,i) {
  readings <- lapply(li_samples,function(id)
     readRDS(file.path("46_ring_dna/li",id,paste0(chr,".rds")))[i, ,drop=FALSE])
  m <- do.call(cbind,lapply(readings,function(x) x[,"modified"]))
  n <- do.call(cbind,lapply(readings,function(x) x[,"coverage"]))
  stopifnot(all(n>=m),min(n,m)>=0)
  value <- 100*m/n
  value[n==0] <- NA_real_
  list(value=value,depth=n)
}
gu_dyads <- function(chr,i) {
  gu <- readRDS(file.path("46_ring_dna/gu",paste0(chr,".rds")))
  stopifnot(identical(colnames(gu$milli),gu_samples))
  raw <- gu$milli[i, ,drop=FALSE]
  good <- rowSums(is.na(raw) | raw<0)==0L
  raw[!is.na(raw) & raw<0] <- NA
  list(value=raw/10,complete=good)
}
source_indices <- function(chr,location) {
  where <- location$grid[location$sub]
  all <- match(where,read_sites(chr)$pos)
  common <- match(where,readRDS(file.path("46_ring_dna/maps",paste0(chr,".rds")))$mm10)
  stopifnot(!anyNA(all),!anyNA(common))
  exact <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))[location$sub]
  list(all=all,common=common,exact=exact)
}
