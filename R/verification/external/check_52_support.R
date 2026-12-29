# Rscript verification/external/check_52_support.R
# Re-form all seven masks from retained raw counts and the separate
# original fraction arrays. Independently check every boundary against
# the source searchsorted operation. One row per chromosome and support.
source("shared/formats.R")
source("shared/precision.R")
source("verification/core/compare.R")
packed <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
panels <- readRDS("51_dyads/tables/panels.rds")
np <- reticulate::import("numpy",convert=FALSE)
checks <- list()
for (chr in paste0("chr",1:19)) {
  reconstructed <- readRDS(file.path("52_neighbors/exact",paste0(chr,".rds")))
  old <- read_npz(file.path(packed,"cg",paste0(chr,".npz")),c("pos","rates"))
  raw <- read_npz(file.path(packed,"quant/adult",paste0(chr,".npz")),c("raw"))$raw
  depth <- raw[,,3]+raw[,,4]
  lower <- do.call(pmin,as.data.frame(depth))
  upper <- do.call(pmax,as.data.frame(depth))
  covered <- rowSums(depth>0)==8
  original <- rowSums(old$rates>=0,dims=1)==32
  expected <- list(intersection=covered & original,adult=covered,mean10=covered & rowSums(depth)>=80,
     min2=rowSums(depth>=2)==8,min5=rowSums(depth>=5)==8,min10=rowSums(depth>=10)==8,
     balanced=covered & lower>=5 & upper<=60 & upper<=3*lower)
  stopifnot(identical(names(expected),names(reconstructed$masks)))
  for (mask in names(expected)) {
    stopifnot(all(expected[[mask]]==reconstructed$masks[[mask]]))
    start <- np$array(old$pos[expected[[mask]]])
    index <- function(x) as.numeric(array_from_file(np$searchsorted(start,x,side="left")))
    z <- reconstructed$regions[[mask]]
    for (name in unique(z$panel)) {
      d <- panels[[name]]
      d <- d[d$chrom==chr,]
      pieces <- z[z$panel==name,]
      support <- rep(TRUE,nrow(d))
      for (window in unique(pieces$window)) {
        x <- pieces[pieces$window==window,]
        if (window=="body") {
          a <- index(d$start)
          b <- index(d$end)
        } else {
          radius <- if (window=="core") 200 else 2000
          a <- index(d$center-radius)
          b <- index(d$center+radius+1)
        }
        i <- j <- 0L
        if (window=="flank") {
          i <- index(d$center-500)
          j <- index(d$center+501)
        }
        stopifnot(identical(d$id,x$id),all(a==x$a & b==x$b & i==x$i & j==x$j),
                  all(b-a-j+i==x$n))
        support <- support & x$n>=(if (window=="body") 20 else 1)
      }
      stopifnot(all(pieces$keep==rep(support,length(unique(pieces$window)))))
    }
    checks[[paste(chr,mask)]] <- data.frame(chrom=chr,support=mask,eligible=sum(expected[[mask]]),
                                      windows=nrow(z),retained=sum(z$keep))
  }
  cat(chr,"all site masks and region memberships exact\n")
}
save_comparison(compare_tables(do.call(rbind,checks),"52_neighbors/tables/site_support.tsv","exact_masks"),
   "verification/external/52_support.tsv")
