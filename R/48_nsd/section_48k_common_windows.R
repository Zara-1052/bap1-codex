# 48_nsd/section_48k_common_windows.R
# At which normal-gain and loss windows do both deposited tracks cover every CG?
# Unit: a 500 bp mm10 cerebellar window and its shared cortical dyads.
# Inputs: 45l Bap1 panel, 46d reciprocal map, 53e/f flanks and 48j mm9 codes.
# Outputs: 48_nsd/tables/{windows.rds,windows_full_precision.rds,
# shared_by_chrom.tsv,encoding_published.tsv} and 48_nsd/sites/chr*.rds
# Working directory: research/R
# Rscript 48_nsd/section_48k_common_windows.R

source("shared/decimal_input.R")
source("shared/precision.R")
source("shared/older_dyads.R")
tables <- "48_nsd/tables"
saved <- "48_nsd/sites"
dir.create(saved,showWarnings=FALSE)
auto <- paste0("chr",1:19)
groups <- c("ncwt","ncko")
folds <- c("11","12","21","22")
data.table::setDTthreads(1L)
missing_code <- 255L
windows <- readRDS("45_acquisition/tables/windows.rds")
panel <- readRDS("45_acquisition/tables/panel.rds")
codebook <- read.delim(file.path(tables,"encoding.tsv"))
# The original overlay reloaded a 12-digit text table. Keep that
# boundary explicit alongside the unrounded BigWig values.
write_precise(codebook,file.path(tables,"encoding_published.tsv"),digits=12L)
published <- tsv_decimal(file.path(tables,"encoding_published.tsv"))

# 1. Derive each normal control trajectory from two sex-balanced
# measurements at each age. Preserve the four selections separately.
fields <- c("chrom","start","n","gc","flag_both","flag_neither","flag_ac_loss","gain_votes","loss_votes",
            paste0("gain",folds),paste0("loss",folds),paste0("screen",folds))
stopifnot(identical(windows$chrom,panel$chrom),all(windows$start==panel$start),
          all(windows$n>=5L),all(windows$start %% 500L==0L),!anyDuplicated(windows[c("chrom","start")]))
x <- windows[fields]
for (fold in folds) {
  pair <- as.integer(strsplit(fold,"",fixed=TRUE)[[1]])
  e <- pair[1]-1L
  a <- pair[2]+7L
  early <- (panel[[paste0("total",e)]]+panel[[paste0("total",e+2L)]])/2
  adult <- (panel[[paste0("total",a)]]+panel[[paste0("total",a+2L)]])/2
  delta <- adult-early
  stopifnot(max(abs(delta-x[[paste0("screen",fold)]]))<1e-5,
            all((delta>=20)==x[[paste0("gain",fold)]]),all((delta<= -20)==x[[paste0("loss",fold)]]))
  x[[paste0("p12",fold)]] <- early
  x[[paste0("adult",fold)]] <- adult
}
print(colSums(x[paste0("gain",folds)]))
print(colSums(x[paste0("loss",folds)]))

# 2. Use equal strand weights, then equal dyad weights. The inferred
# fraction removes the three amplitude constants. Bounds fill missing
# entries among a hypothetical three calls per group. An explicit
# zero needs at least one contributor and can have two missing calls.
decode_scores <- function(legend,code) {
  stopifnot(identical(as.integer(legend$code),0:16),all(code>=0 & code<=16))
  extract <- function(v) matrix(v[code+1L],ncol=2L)
  raw <- extract(legend$observed)
  fraction <- extract(legend$unscaled)
  contributors <- extract(legend$contributors)
  minimum <- pmax(contributors,1)
  ones <- round(fraction*minimum)
  cbind(raw=rowMeans(raw),binary=rowMeans(fraction),
     forward=raw[,1],reverse=raw[,2],positive=rowMeans(code>0L),
     partial=rowMeans(contributors>0 & contributors<3),
     known_three=rowMeans(contributors==3),low=rowMeans(ones)/3,
     high=rowMeans(ones+3-minimum)/3)
}

# 3. Lift a dyad only when it has a one-to-one match and the
# surrounding eight bases agree. Reverse the two measured values
# whenever the chain places the CpG on the opposite strand.
overlay_chr <- function(chr) {
  rows <- which(x$chrom==chr)
  starts <- x$start[rows]
  n <- length(starts)
  pos <- readRDS(file.path("53_sequence/grid",paste0(chr,".rds")))$pos
  exact <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))
  tile <- match(pos %/% 500L*500L,starts)
  inside <- which(!is.na(tile))
  stopifnot(all(diff(starts)>0),all(tabulate(tile,n)==x$n[rows]))
  j <- inside[exact[inside]]
  group <- tile[j]
  map <- read_dyad_map(chr)
  index <- match(pos[j],map$reciprocal$mm10)
  mapped <- map$reciprocal[index, ]
  reference <- match(mapped$mm9,map$mm9)
  flip <- mapped$strand=="-"
  stopifnot(!anyNA(reference),!anyDuplicated(reference),all(mapped$mm10==pos[j]))
  qc <- data.frame(aligned=tabulate(group,n),reversed=tabulate(group[flip],n))
  codes <- list()
  shared <- rep(TRUE,length(j))
  for (g in groups) {
    z <- readRDS(file.path("48_nsd/codes",paste0(g,"_",chr,".rds")))[reference, ,drop=FALSE]
    z[flip, ] <- z[flip,2:1,drop=FALSE]
    paired <- z[,1]!=missing_code & z[,2]!=missing_code
    qc[[paste0(g,"_paired")]] <- tabulate(group[paired],n)
    shared <- shared & paired
    codes[[g]] <- z
  }
  qc$shared <- tabulate(group[shared],n)
  stopifnot(all(qc$shared<=qc$aligned & qc$aligned<=x$n[rows]))
  detail <- data.frame(window=rows[tile[inside]]-1L,mm10=pos[inside],aligned=exact[inside])
  detail$mm9 <- detail$reversed <- detail$shared <- NA
  detail$mm9[detail$aligned] <- mapped$mm9
  detail$reversed[detail$aligned] <- flip
  detail$shared[detail$aligned] <- shared
  saveRDS(detail,file.path(saved,paste0(chr,".rds")))

  # 4. Retain the original window even when no dyad passes. Its
  # missing score is distinct from an observed mean of zero.
  summarize <- function(book) {
    values <- qc
    for (g in groups) {
      z <- decode_scores(book[book$group==g, ],codes[[g]][shared, ,drop=FALSE])
      count <- qc$shared
      raw <- rowsum(z,group[shared])
      at <- as.integer(rownames(raw))
      m <- matrix(NA_real_,n,ncol(raw),dimnames=list(NULL,paste0(g,"_",colnames(raw))))
      m[at, ] <- raw/count[at]
      stopifnot(all(is.na(m[,1])==(count==0L)),
             max(abs(m[at,1]-(m[at,3]+m[at,4])/2))<1e-12,
             max(abs(m[at,5]-m[at,6]-m[at,7]))<1e-12)
      for (k in at[seq(1L,length(at),by=200L)]) {
        direct <- mean(z[group[shared]==k,"raw"])
        stopifnot(abs(direct-m[k,1])<1e-12)
      }
      values <- cbind(values,m)
    }
    values
  }
  cat(chr,nrow(detail),"eligible,",sum(qc$aligned),"mapped,",sum(qc$shared),"observed on all strands\n")
  list(rows=rows,printed=summarize(published),full=summarize(codebook),
       counts=data.frame(chrom=chr,n=nrow(detail),as.list(colSums(qc))))
}
parts <- lapply(auto,overlay_chr)
order <- order(unlist(lapply(parts,"[[","rows")))
combine <- function(key) cbind(x,do.call(rbind,lapply(parts,"[[",key))[order, ])
observed <- combine("printed")
full <- combine("full")
qc <- do.call(rbind,lapply(parts,"[[","counts"))
print(colSums(qc[-1]))
print(table(observed$gain_votes,observed$n==observed$shared))
write_precise(qc,file.path(tables,"shared_by_chrom.tsv"))
saveRDS(observed,file.path(tables,"windows.rds"))
saveRDS(full,file.path(tables,"windows_full_precision.rds"))
cat(nrow(observed),"windows retained with both encoding precisions in",tables,"\n")
