# 51_dyads/section_51m_distance_bands.R
# Where do the two forms of CG modification change sign around a
# summit? Unit: a center and all common CpGs in a distance band.
# Inputs: 51a panels, 01 common grid, 04 mm10 sizes and two artifact BEDs.
# Outputs: 51_dyads/distance/chr*.{rds,tsv.gz}, tables/radial_inputs.tsv,
# distance_anchors.tsv.gz. Working directory: research/R
# Rscript 51_dyads/section_51m_distance_bands.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
folder <- "51_dyads/distance"
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
panels <- readRDS(file.path(tables,"panels.rds"))
selected <- c("atac_gain","atac_loss","atac_other","ac_gain","ac_loss","ub_gain","ub_loss","ring_gain",
         "ring_loss","me3_gain","me3_loss","frank_Early","frank_Late","frank_Both")
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
files <- file.path(mariner,c("tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed"))
sizes <- read.delim("04_reference/tables/sequence.tsv")
edges <- c(-1,100,200,300,400,500,750,1000,1500,2000,3000,5000,10000,20000)
folds <- list(all=1:4,batch1=c(1,3),batch2=c(2,4),F1=1,F2=2,M1=3,M2=4)
labels <- c("m0","h0","m1","h1","mm","mh","hm","hh")
data.table::setDTthreads(1L)
sha <- function(file) digest::digest(file=file,algo="sha256")
program <- sha("51_dyads/section_51m_distance_bands.R")

# 1. Retain the primary windows and a second set of centers for which
# the entire 40,001 bp interval avoids both masks and lies on mm10.
mask <- bind_rows(lapply(files,function(file)
  data.table::fread(file,header=FALSE,select=1:3,col.names=c("chrom","start","end"),data.table=FALSE)))
samples <- panels[intersect(names(panels),selected)]
anchors <- bind_rows(lapply(samples,function(x) x[c("chrom","center")]),.id="panel") %>%
  mutate(start=center-20000L,end=center+20001L)
stopifnot(!anyDuplicated(anchors[c("chrom","center","panel")]))
anchors$wide <- !overlaps_bed(anchors,mask) & anchors$start>=0 &
                anchors$end<=sizes$length[match(anchors$chrom,sizes$chrom)]
print(count(anchors,panel,wide))
write_precise(anchors,file.path(tables,"distance_anchors.tsv.gz"))
lower <- head(edges,-1)+1L
upper <- tail(edges,-1)
bands <- data.frame(band=c("core","flank",paste(lower,upper,sep="_")),
                    lo=c(0,501,lower),hi=c(200,2000,upper))

# 2. Form the four products before spatial averaging. The columns
# come from the mean of each group in the indicated subset of pools.
moments <- function(adult,which) {
  average <- function(columns) Reduce("+",as.data.frame(adult[,columns,drop=FALSE]))/length(columns)
  m0 <- average(2*which-1)
  h0 <- average(2*which)
  m1 <- average(2*which+7)
  h1 <- average(2*which+8)
  cbind(m0,h0,m1,h1,mm=m0*m1,mh=m0*h1,hm=h0*m1,hh=h0*h1)
}

# 3. For a band [lo,hi] take all positions up to hi then remove
# those strictly closer than lo. Keep zero-site bands missing. The
# cumulative additions use the same binary64 precision as the files.
band_positions <- function(pos,center,lo,hi) {
  outer <- site_bounds(pos,center-hi,center+hi+1)
  inner <- if (lo>0) site_bounds(pos,center-lo+1,center+lo) else NULL
  width <- outer$n
  if (!is.null(inner)) width <- width-inner$n
  stopifnot(all(width>=0))
  list(outer=outer,inner=inner,n=width)
}
band_sums <- function(cum,indices) {
  delta <- function(b) cum[b$right+1L,,drop=FALSE]-cum[b$left+1L,,drop=FALSE]
  y <- delta(indices$outer)
  if (!is.null(indices$inner)) y <- y-delta(indices$inner)
  y
}
measure_distance <- function(chr) {
  np <- reticulate::import("numpy",convert=FALSE)
  x <- common_grid(chr)
  adult <- x$value[,17:32]*.01
  region <- anchors[anchors$chrom==chr,c("panel","chrom","center","wide")]
  by_group <- split(seq_len(nrow(region)),region$panel)
  slots <- lapply(seq_len(nrow(bands)),function(j)
    band_positions(x$pos,region$center,bands$lo[j],bands$hi[j]))
  columns <- list()
  for (fold in names(folds)) {
    values <- moments(adult,folds[[fold]])
    prefix <- np$cumsum(values,axis=0L,dtype="float64")
    cum <- rbind(0,array_from_file(prefix))
    projected <- lapply(slots,function(b) band_sums(cum,b))
    columns[[fold]] <- projected
  }

  # 4. Store per-element values for the two primary regions. Compare
  # equal locus and equal site weighting on each supported distance.
  stored <- region
  rows <- list()
  for (j in seq_len(nrow(bands))) {
    b <- bands[j,]
    n <- slots[[j]]$n
    values <- do.call(cbind,unname(lapply(columns,"[[",j)))
    ordinary <- b$band %in% c("core","flank")
    if (ordinary) {
      rates <- values/ifelse(n>0,n,NA_real_)
      colnames(rates) <- paste(b$band,rep(names(folds),each=8),labels,sep="_")
      stored <- cbind(stored,rates)
      stored[[paste0(b$band,"_n")]] <- n
    }
    for (panel in names(by_group)) {
      i <- by_group[[panel]]
      measured <- i[n[i]>0]
      for (mask in if (ordinary) c("original","wide") else "wide") {
        chosen <- if (mask=="wide") measured[region$wide[measured]] else measured
        if (!length(chosen)) next
        for (mode in c("locus","site")) {
          w <- if (mode=="locus") 1/n[chosen] else rep(1,length(chosen))
          total <- drop(crossprod(w,values[chosen,,drop=FALSE]))
          products <- matrix(total,ncol=8,byrow=TRUE,dimnames=list(NULL,labels))
          denominator <- if (mode=="site") sum(n[chosen]) else length(chosen)
          rows[[length(rows)+1L]] <- data.frame(panel,chrom=chr,b,fold=names(folds),mask,mode,n=length(chosen),
                                      n_sites=sum(n[chosen]),denom=denominator,products,row.names=NULL)
        }
      }
    }
  }
  totals <- bind_rows(rows)
  positions <- file.path(folder,paste0(chr,".rds"))
  exchange <- file.path(folder,paste0(chr,".tsv.gz"))
  saveRDS(stored,positions)
  write_precise(totals,exchange,13)
  cat(chr,nrow(stored),"centers,",nrow(totals),"distance summaries\n")
  data.frame(chrom=chr,n=nrow(stored),summaries=nrow(totals),source=program,
             hash=sha(positions),sums=sha(exchange))
}
results <- parallel::mclapply(autosomes,measure_distance,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",results[[bad[1]]])
write_precise(bind_rows(results),file.path(tables,"radial_inputs.tsv"))
cat("Distance measurements in",folder,"\n")
