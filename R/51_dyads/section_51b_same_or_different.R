# 51_dyads/section_51b_same_or_different.R
# Do the two modifications change at the same position or merely
# somewhere in the same gene? Unit: an ordered pair of measurements.
# Inputs: 01 CpG positions, 51a regions and pool order.
# Outputs: 51_dyads/moments/chr*.rds, tables/fractions_matrix.tsv.gz,
# fractions_test_matrix.tsv.gz and same_gene_example.tsv.
# Working directory: research/R
# Rscript 51_dyads/section_51b_same_or_different.R

source("51_dyads/positions.R")
source("51_dyads/moments.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
folder <- "51_dyads/moments"
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
widths <- c(25000L,5000L,1000L,200L)
panels <- readRDS(file.path(tables,"panels.rds"))
data.table::setDTthreads(1L)

# 1. At one gene, pair each CpG with itself and then with every
# other CpG in that gene. Estimate the genotype change in each mark
# in a different adult batch. Reverse those roles in 51c.
example <- function() {
  gene <- subset(panels$genes,chrom=="chr19" & ncg>=30 & ncg<=40)[1,]
  x <- common_grid("chr19")
  sites <- site_windows(x$pos,gene,"body")
  y <- x$value[sites$index,]
  # Each pool has adjacent 5mCG and 5hmCG columns in 01 order.
  m1 <- rowMeans(y[,c(25,29)])-rowMeans(y[,c(17,21)])
  h2 <- rowMeans(y[,c(28,32)])-rowMeans(y[,c(20,24)])
  n <- nrow(y)
  same <- mean(m1*h2)
  locus <- mean(m1)*mean(h2)
  other <- mean(outer(m1,h2)[row(diag(n))!=col(diag(n))])
  stopifnot(abs((n*locus-same)/(n-1)-other)<1e-10)
  cat(gene$name,n,"sites. Same",same,"locus",locus,"different",other,"squared points\n")
  data.frame(id=gene$id,name=gene$name,chrom=gene$chrom,pos=x$pos[sites$index],
             m_batch1=m1,h_batch2=h2,same_product=m1*h2)
}
first <- example()
print(head(first))
write_precise(first,file.path(tables,"same_gene_example.tsv"))

# 2. Repeat over all coordinates. Give each nonempty region one vote,
# then allow only regions with at least two dyads. Save every numerator
# before contrasting pools or omitting chromosomes.
measure <- function(chr,folder) {
  x <- common_grid(chr)
  grams <- means <- index <- list()
  for (panel in names(panels)) {
    region <- panels[[panel]]
    region <- region[region$chrom==chr,]
    if (!nrow(region)) next
    for (window in zone_names(region)) {
      sites <- site_windows(x$pos,region,window)
      if (!length(sites$index)) next
      v <- x$value[sites$index,,drop=FALSE]
      moments <- locus_moments(v,sites)
      if (panel=="grid") {
        grid <- nested_moments(x$pos[sites$index],v,widths)
        moments$dyad_weighted <- grid$data
      }
      for (series in names(moments)) {
        supported <- if (series=="multi") sites$n>=2 else sites$n>0
        n_site <- sum(sites$n[supported])
        n <- if (series=="dyad_weighted") n_site else sum(supported)
        for (metric in names(moments[[series]])) {
          value <- moments[[series]][[metric]]
          kind <- if (metric=="mean") "mean" else "gram"
          stopifnot(all(is.finite(value)),min(value)>= -1e-6)
          if (kind=="gram") {
            stopifnot(all(abs(value-t(value))<=1e-6+1e-9*abs(value)))
            offset <- length(grams)
            grams[[offset+1L]] <- unname(value)
          } else {
            offset <- length(means)
            means[[offset+1L]] <- unname(value)
          }
          n_sub <- if (series=="dyad_weighted") unname(grid$n_sub[metric]) else n
          index[[length(index)+1L]] <- data.frame(panel,window,series,metric,chrom=chr,n_input=nrow(region),
                                           n,n_site,n_sub,kind,offset)
        }
      }
    }
  }
  path <- file.path(folder,paste0(chr,".rds"))
  saveRDS(list(gram=grams,mean=means),path)
  catalog <- do.call(rbind,index)
  catalog$digest <- digest::digest(file=path,algo="sha256")
  cat(chr,nrow(x$value),"common dyads,",nrow(catalog),"moment rows\n")
  catalog
}

# 3. Retain the original chromosome 19 pilot independently. The full
# comparison starts with a fresh chromosome 19 read as well.
pilot <- file.path(folder,"pilot")
dir.create(pilot,showWarnings=FALSE)
test <- measure("chr19",pilot)
write_precise(test,file.path(tables,"fractions_test_matrix.tsv.gz"))
by_chr <- parallel::mclapply(autosomes,measure,folder=folder,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chr,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",by_chr[[bad[1]]])
catalog <- do.call(rbind,by_chr)
stopifnot(identical(unique(test$digest),unique(catalog$digest[catalog$chrom=="chr19"])))
write_precise(catalog,file.path(tables,"fractions_matrix.tsv.gz"))
cat("Gram matrices and library numerators saved in",folder,"\n")
