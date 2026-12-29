# 51_dyads/section_51p_direct_products.R
# Can direct library differences reproduce the result without using
# precomputed Gram matrices or the common-site array?
# Unit: a gene or summit window, then a shared CpG in 32 original tracks.
# Inputs: 01 file names, 03 coding bodies, 40a peak sets, raw BigWigs.
# Outputs: 51_dyads/direct/chr*.tsv.gz and tables/{direct_inputs,
# direct_products}.tsv. Working directory: research/R
# Rscript 51_dyads/section_51p_direct_products.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
tables <- "51_dyads/tables"
folder <- "51_dyads/direct"
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
autosomes <- paste0("chr",1:19)
sizes <- read.delim("04_reference/tables/sequence.tsv")
samples <- readRDS("01_measurements/tables/library_qc.rds")
data.table::setDTthreads(1L)
genes <- data.table::fread("03_regions/tables/genes.tsv.gz",data.table=FALSE) %>% filter(clean)

# 1. Start from reported positions in the first library. Bring in
# each other track at those positions. The early libraries restrict
# coverage but never enter the adult effect.
read_original <- function(chr) {
  n <- sizes$length[match(chr,sizes$chrom)]
  query <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,n))
  values <- NULL
  for (j in 1:nrow(samples)) for (mark in c("mc","hmc")) {
    file <- file.path(repos,samples[[mark]][j])
    z <- rtracklayer::import(file,which=query)
    coordinates <- BiocGenerics::start(z)-1L
    stopifnot(all(BiocGenerics::width(z)==1),all(diff(coordinates)>0))
    if (is.null(values)) {
      first <- coordinates
      values <- matrix(NA_integer_,length(first),32)
    }
    i <- match(first,coordinates)
    values[,2*j-as.integer(mark=="mc")] <- as.integer(round(z$score[i]*1000))
  }
  use <- complete.cases(values)
  list(pos=first[use],values=values[use,17:32]/10)
}

# 2. Define batch, sex and shared comparisons from the library labels.
# Obtain each direct effect at each dyad before inspecting a window.
effects <- function(y) {
  adult <- filter(samples,stage=="adult")
  difference <- function(keep) {
    control <- which(keep & adult$condition=="control")
    mutant <- which(keep & adult$condition=="mutant")
    stopifnot(length(control)==length(mutant),length(control)>0)
    x <- function(ids,offset) rowMeans(y[,2*ids-offset,drop=FALSE])
    cbind(M=x(mutant,1)-x(control,1),H=x(mutant,0)-x(control,0))
  }
  list(adult_batch=list(difference(adult$batch==1),difference(adult$batch==2)),
       adult_sex=list(difference(adult$sex=="male"),difference(adult$sex=="female")),
       adult_shared=rep(list(difference(rep(TRUE,8))),2))
}
cases <- list()
for (mark in c("atac","ub","ring")) {
  panel <- readRDS(file.path("40_spatial/panels",paste0(mark,"_metadata.rds")))
  for (role in if (mark=="atac") c("gain","loss") else "gain")
    cases[[paste(mark,role,sep="_")]] <- filter(panel,selected,direction==role) %>%
          transmute(chrom,center,start=center-2000L,end=center+2001L,n_core,n_flank)
}
cases$genes <- genes[c("chrom","start","end")]

# 3. For a different CpG in the same region subtract the current
# value from the sum of all values, then divide by the remaining n−1.
# This implementation deliberately evaluates individual differences.
direct <- function(a,b,region,n) {
  by_locus <- function(z) rowsum(z,region,reorder=FALSE)
  mean_a <- by_locus(a)/n
  sum_b <- by_locus(b)
  mean_b <- sum_b/n
  cross <- function(x,y) (x[,1]*y[,2]+x[,2]*y[,1])/2
  site <- drop(by_locus(cross(a,b)))/n
  locus <- cross(mean_a,mean_b)
  others <- (sum_b[region,,drop=FALSE]-b)/pmax(n[region]-1,1)
  other <- drop(by_locus(cross(a,others)))/n
  other[n==1] <- NA_real_
  data.frame(site,locus,within=site-locus,other)
}
measure <- function(chr) {
  x <- read_original(chr)
  differences <- effects(x$values)
  rows <- list()
  for (panel in names(cases)) {
    z <- cases[[panel]]
    z <- z[z$chrom==chr,]
    z <- z[order(z$start),]
    left <- findInterval(z$start-1L,x$pos)
    right <- findInterval(z$end-1L,x$pos)
    width <- right-left
    row <- rep(seq_len(nrow(z)),width)
    pos <- sequence(width,from=left+1L)
    if (panel=="genes") windows <- list(body=width[row]>=20L) else {
      distance <- abs(x$pos[pos]-z$center[row])
      windows <- list(core=distance<=200,flank=distance>500)
    }
    for (window in names(windows)) {
      use <- windows[[window]]
      count <- tabulate(row[use],nrow(z))
      if (window!="body") stopifnot(all(count==z[[paste0("n_",window)]]))
      chosen <- count>0
      group <- cumsum(chosen)[row[use]]
      id <- pos[use]
      summary <- data.frame(panel,z[chosen,c("chrom","start","end")],window,n=count[chosen])
      for (name in names(differences)) {
        d <- differences[[name]]
        value <- direct(d[[1]][id,],d[[2]][id,],group,count[chosen])
        names(value) <- paste(name,names(value),sep="_")
        summary <- cbind(summary,value)
      }
      rows[[paste(panel,window)]] <- summary
    }
  }
  result <- bind_rows(rows)
  path <- file.path(folder,paste0(chr,".tsv.gz"))
  write_precise(result,path,14)
  cat(chr,length(x$pos),"positions present in every track,",nrow(result),"region rows\n")
  data.frame(chrom=chr,common=length(x$pos),regions=nrow(result),sha256=digest::digest(file=path,algo="sha256"))
}
# Import in the parent process before independent chromosome reads.
stopifnot(requireNamespace("rtracklayer",quietly=TRUE))
results <- parallel::mclapply(rev(autosomes),measure,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) stop(rev(autosomes)[bad[1]]," ",results[[bad[1]]])
write_precise(bind_rows(results),file.path(tables,"direct_inputs.tsv"))

# 4. Keep one result per component and library assignment. Agreement
# with the matrix calculation is measured in verification, separately.
data <- bind_rows(lapply(autosomes,function(chr)
         data.table::fread(file.path(folder,paste0(chr,".tsv.gz")),data.table=FALSE,na.strings="NA")))
summaries <- list()
for (x in group_split(group_by(data,panel,window))) for (series in c("all","multi")) {
  u <- if (series=="all") x else filter(x,n>=2)
  fields <- c("site","locus","within",if (series=="multi") "other")
  for (split in c("adult_batch","adult_shared","adult_sex")) for (component in fields) {
    value <- u[[paste(split,component,sep="_")]]
    stopifnot(all(is.finite(value)))
    summaries[[length(summaries)+1L]] <- data.frame(panel=x$panel[1],window=x$window[1],
         series,split,component,n=nrow(u),n_site=sum(u$n),direct=mean(value))
  }
}
products <- bind_rows(summaries)
print(filter(products,series=="all",split=="adult_batch"))
write_precise(products,file.path(tables,"direct_products.tsv"))
cat("Direct products saved in",tables,"\n")
