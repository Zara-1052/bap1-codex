# 24_scale/section_24l_identity_tests.R
# Do the H3K27me3 label swaps survive changes in bin size and counting rule?
# Unit: one plotted track × candidate public library on one chromosome.
# Inputs: public fragments, 02b plotted signal, 22d sample registry,
# 24e4 native 1 kb profiles and the BigWig zoom summaries.
# Outputs: tables/identity/ for 50 bp coverage, sparse-bin containment,
# 1 kb midpoint profiles, 5 kb zoom and fixed-width comparisons.
# Working directory: research/R
# Rscript 24_scale/section_24l_identity_tests.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
out <- "24_scale/tables/identity"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
sizes <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
samples <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))
assays <- c(ub="H2AK119ub",ac="H3K27ac",me3="H3K27me3")
focus <- Sys.getenv("BAP1_SCALE_MARK")
marks <- if(nzchar(focus)) intersect(focus,names(assays)) else names(assays)
paired <- file.path(work,"retained",c("opus/fragments_me3_adult","polycomb/fragments"),
                    "SRR37101551.parquet")
stopifnot(length(unique(tools::md5sum(paired)))==1L)
cat("SRR37101551 in the two archives",unname(tools::md5sum(paired)),"\n")

# 24l.1  Three measurements from a candidate's paired fragments ----
# In each chromosome keep every overlap and also count only high quality
# unique spans. Separately count one right-central midpoint in 1 kb and
# 5 kb bins. Fragment start is zero based and the right endpoint excluded.
overlap_counts <- function(d,n) {
  first <- d$left%/%50L+1L
  after <- (d$left+d$span-1L)%/%50L+2L
  cumsum(tabulate(first,n)-tabulate(after,n))
}
candidate_profiles <- function(meta,chromosomes) {
  folder <- if (meta$mark=="me3") "opus/fragments_me3_adult" else "fragments"
  path <- file.path(work,"retained",folder,paste0(meta$srr,".parquet"))
  f <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  result <- list()
  for (chr in chromosomes) {
    d <- f[ch==as.integer(sub("chr","",chr))]
    high <- unique(d[mapq>=30L],by=c("left","span"))
    L <- sizes[V1==chr,V2]
    midpoint <- high$left+high$span%/%2L
    profile <- list(n=nrow(d),mid5=tabulate(midpoint%/%5000L+1L,L%/%5000L+1L),
                    mid1=tabulate(midpoint%/%1000L+1L,ceiling(L/1000)))
    if (chr %in% c("chr19","chr2")) {
      profile$all <- overlap_counts(d,L%/%50L+1L)
      profile$q30u <- overlap_counts(high,L%/%50L+1L)
    }
    result[[chr]] <- profile
  }
  result
}
center_within <- function(x,group) {
  for (g in unique(group)) x[,group==g] <- x[,group==g]-rowMeans(x[,group==g,drop=FALSE])
  x
}
# Search all permitted candidates. Report the second largest correlation
# because a profile common to the genotype can itself correlate strongly.
best_pair <- function(rho) {
  k <- t(apply(rho,1,order,decreasing=TRUE))
  i <- seq_len(nrow(rho))
  data.table(track=rownames(rho),best_library=colnames(rho)[k[,1]],
             r_best=rho[cbind(i,k[,1])],r_second=rho[cbind(i,k[,2])])
}
zoom_means <- function(path,chr,size,n) {
  # Reproduce the BigWig reader's default zoom-level summaries. With
  # nBins requested they are spread across the length of the chromosome.
  f <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(f$close())
  y <- reticulate::py_to_r(f$stats(chr,0L,as.integer(size),type="mean",nBins=as.integer(n),numpy=TRUE))
  y[!is.finite(y)] <- 0
  as.numeric(y)
}
fixed_means <- function(x,size) {
  # The comparable 5 kb measurement uses the same fixed edges as the
  # midpoint counts. Keep the last partial window's actual width.
  widths <- rep(50,length(x))
  widths[length(x)] <- size-50*(length(x)-1L)
  group <- (seq_along(x)-1L)%/%100L
  as.numeric(rowsum(x*widths,group)/rowsum(widths,group))
}

# 24l.2  Match location and sparsity at 50 bp, within genotype ----
for (k in marks) {
  native <- readRDS(file.path("24_scale/tables/trace",paste0("native_",k,".rds")))
  tracks <- native$track
  tracks[,key:=paste0(mark,"_",condition,replicate)]
  candidates <- samples[stage=="adult" & mark==k][order(name)]
  chroms <- if (k=="me3") c("chr19","chr2","chr17","chr18") else "chr19"
  profiles <- list()
  for (i in seq_len(nrow(candidates))) {
    profiles[[candidates$name[i]]] <- candidate_profiles(candidates[i],chroms)
    cat(format(Sys.time()),k,candidates$name[i],"loaded\n")
    gc()
  }
  for (chr in intersect(chroms,c("chr19","chr2"))) {
    L <- sizes[V1==chr,V2]
    matrix <- vapply(tracks$track,function(id) read_track(chr,id,bins),numeric(ceiling(L/50)))
    if (L%%50L==0L) matrix <- rbind(matrix,0)
    containment <- correlations <- list()
    full <- seq_len(L%/%50L)
    for (i in seq_len(nrow(tracks))) {
      t <- matrix[,i]
      same <- tracks$condition==tracks$condition[i]
      sparse <- rowSums(matrix[,same,drop=FALSE]>0)<=sum(same)%/%2L
      for (j in seq_len(nrow(candidates))) {
        lib <- candidates$name[j]
        p <- profiles[[lib]][[chr]]
        if (tracks$condition[i]==candidates$genotype[j]) {
          nz <- t>0
          covered <- p$all>0
          containment[[paste(i,j)]] <- data.table(chrom=chr,track=sub(".bw$","",basename(tracks$path[i])),
            library=lib,track_nonzero_bins=sum(nz),library_covered_bins=sum(covered),library_fragments=p$n,
            containment=sum(nz & covered)/sum(nz),
            containment_sparse=sum(nz & covered & sparse)/max(sum(nz & sparse),1),
            jaccard=sum(nz & covered)/sum(nz | covered))
        }
        if (chr!="chr19") next
        for (version in c("all","q30u")) {
          z <- t[full]
          y <- p[[version]][full]
          use <- z>0 | y>0
          bad <- sum(z==0 & y>0)
          correlations[[paste(i,j,version)]] <- data.table(mark=unname(assays[k]),chrom=chr,
             mode=version,track=basename(tracks$path[i]),library=lib,run=candidates$srr[j],
             date=candidates$date[j],r_sqrt=cor(sqrt(z[use]),sqrt(y[use])),
             zt_cov=bad/max(1,sum(z==0)),cov_zt=bad/max(1,sum(y>0)),n_bins_nz=sum(use))
        }
      }
    }
    tested <- rbindlist(containment)
    winners <- tested[, .SD[which.max(containment_sparse)],by=track]
    print(winners[,.(track,library,containment_sparse)])
    write_precise(tested,file.path(out,paste0("containment_",k,"_",chr,".tsv")))
    if (chr=="chr19")
      write_precise(rbindlist(correlations),file.path(out,paste0("sqrt_",k,".tsv")))
  }

  # 24l.3  Replace coverage by 1 kb midpoint counts ----
  # Compare all bins, then bins with signal on both sides separately.
  # The second pass also removes the genotype-specific average profile.
  x <- native$kb
  colnames(x) <- tracks$key
  y <- vapply(profiles,function(p) p$chr19$mid1,integer(nrow(x)))
  tx <- log1p(sweep(x,2,colMeans(x),"/"))
  fy <- log1p(sweep(y,2,colMeans(y),"/"))
  keep <- rowSums(tx)>0 & rowSums(fy)>0
  raw <- cor(tx,fy)
  selected <- cor(tx[keep,],fy[keep,])
  residual <- cor(center_within(tx[keep,],tracks$condition),
                  center_within(fy[keep,],candidates$genotype))
  match_1kb <- best_pair(raw)
  match_1kb[,c("mark","genotype_agrees"):=list(k,grepl("ctrl",track)==grepl("Ctrl",best_library))]
  stopifnot(!anyDuplicated(match_1kb$best_library),all(match_1kb$genotype_agrees))
  print(match_1kb)
  write_precise(match_1kb,file.path(out,paste0("best_1kb_",k,".tsv")))
  saveRDS(list(raw=raw,keep=keep,selected=selected,residual=residual,signal=x,counts=y),
          file.path(out,paste0("one_kb_",k,".rds")))

  # 24l.4  Is the answer stable to the lab reader's zoom approximation? ----
  if (k=="me3") {
    checks <- matrices <- list()
    for (chr in c("chr17","chr18","chr19")) {
      L <- sizes[V1==chr,V2]
      n <- L%/%5000L+1L
      means <- list(zoom=vapply(tracks$path,zoom_means,numeric(n),chr=chr,size=L,n=n),
                    fixed=vapply(tracks$track,function(id) fixed_means(read_track(chr,id,bins),L),numeric(n)))
      y <- vapply(profiles,function(p) p[[chr]]$mid5,integer(n))
      for (method in names(means)) {
        x <- log1p(means[[method]])
        colnames(x) <- sub(".bw$","",basename(tracks$path))
        for (scope in c("all","genotype")) {
          if (scope=="genotype") {
            r <- cor(center_within(x,tracks$condition),center_within(log1p(y),candidates$genotype))
            r[outer(tracks$condition,candidates$genotype,"!=")] <- -9
          } else r <- cor(x-rowMeans(x),log1p(y)-rowMeans(log1p(y)))
          m <- best_pair(r)
          setnames(m,"best_library","best_public")
          m[,expected_public:=sub("me3mut","me3LateMut",sub("me3ctrl","me3LateCtrl",track))]
          m[,matches:=best_public==expected_public]
          id <- paste(method,scope,chr)
          matrices[[id]] <- r
          checks[[id]] <- cbind(method=method,scope=scope,chrom=chr,m)
        }
      }
    }
    saveRDS(matrices,file.path(out,"five_kb_matrices.rds"))
    write_precise(rbindlist(checks),file.path(out,"five_kb.tsv"))
  }
}
cat("Saved profile and containment comparisons in",out,"\n")
