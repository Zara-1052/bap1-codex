# 84_spatial_recount/direct_cytosines.R
# Query the original coordinate-sorted calls and the two generations
# of tracks. Keep positions in mm10 zero-based coordinates throughout.
source("84_spatial_recount/recount_design.R")

# For one library, split each Tabix answer back into its query. A site
# found in two overlapping queries contributes once to each query.
read_count_export <- function(file,ranges) {
  stream <- Rsamtools::TabixFile(file)
  open(stream)
  on.exit(close(stream))
  header <- Rsamtools::headerTabix(stream)$header
  stopifnot(identical(header,"# Chrom Start num_modC num_mC num_hmC num_C num_total strand"))
  lines <- Rsamtools::scanTabix(stream,param=ranges)
  x <- data.table::fread(text=paste(unlist(lines,use.names=FALSE),collapse="\n"),
               header=FALSE,sep="\t",data.table=FALSE,
               col.names=c("chr","start","T","M","H","unmodified","total","strand"))
  x$pos <- x$start-1L
  x$depth <- x$T+x$unmodified
  split(x,rep(seq_along(lines),lengths(lines)))
}

# The padded reference starts two bases before the requested interval.
# For a reference G read the trinucleotide in the reverse direction.
motif_at <- function(sequence,index) {
  i <- index+2L
  forward <- substring(sequence,i,i)=="C"
  tri <- substring(sequence,i,i+2L)
  j <- i[!forward]
  tri[!forward] <- chartr("ACGT","TGCA",paste0(substring(sequence,j,j),
                         substring(sequence,j-1L,j-1L),substring(sequence,j-2L,j-2L)))
  valid <- grepl("^C[ACGT][ACGT]$",tri)
  result <- rep("",length(index))
  result[valid & startsWith(tri,"CC")] <- "CC"
  result[valid & startsWith(tri,"CA")] <- "other_CA"
  result[tri=="CAC"] <- "CAC"
  result[tri=="CTC"] <- "CTC"
  result
}

# Read each track in genomic order. The earlier BigWigs supply only
# the coverage check. CG numerators and denominators come from counts.
read_locus <- function(i,sites,sequences,counts,bigwigs) {
  s <- sites[i, ]
  sequence <- sequences[[i]]
  position <- seq.int(s$a,s$b-1L)
  stopifnot(nchar(sequence)==length(position)+4L)
  ref <- position[substring(sequence,seq_along(position)+2L,seq_along(position)+3L)=="CG"]
  raw <- array(NA_integer_,c(length(ref),length(counts),4L),
               dimnames=list(NULL,NULL,c("M","H","T","depth")))
  for (j in seq_along(counts)) {
    v <- counts[[j]][[i]]
    v <- v[v$pos>=s$a & v$pos<s$b, ]
    index <- match(v$pos,ref)
    bad <- which(is.na(index) | duplicated(index) | v$strand!="." | paste0("chr",v$chr)!=s$chrom |
                 v$M+v$H>v$T | v$depth>v$total)
    if (length(bad)) { print(v[bad[1], ]); stop("Invalid record in ",names(counts)[j]) }
    raw[index,j, ] <- as.matrix(v[c("M","H","T","depth")])
  }
  depth <- raw[,,"depth"]
  complete <- rowSums(is.finite(depth) & depth>0)==ncol(depth)
  get_signal <- function(bw) array_from_file(bw$values(s$chrom,as.integer(s$a),as.integer(s$b),numpy=TRUE))
  legacy <- rep(TRUE,length(ref))
  for (bw in bigwigs$cg) legacy <- legacy & is.finite(get_signal(bw)[ref-s$a+1L])
  em <- vapply(bigwigs$ch,get_signal,numeric(length(position)))
  measured <- which(rowSums(is.finite(em))==2L)
  motif <- rep("",length(position))
  motif[measured] <- motif_at(sequence,measured)
  list(id=s,position=position,ref=ref,raw=raw,depth=depth,coverage=complete,
       common=complete & legacy,em=em,motif=motif)
}

# For a single band, compute one percentage per position before the
# arithmetic mean. Additional T5 columns require all pools at depth 5.
read_band <- function(site,name,keep) {
  positions <- site$position[keep]
  ref <- site$ref %in% positions
  cg <- ref & site$common
  depth <- site$depth[cg,,drop=FALSE]
  high <- rowSums(depth>=5L)==ncol(depth)
  if (!any(cg)) stop("Empty CG band ",name," at row ",site$id$row)
  out <- list(row=site$id$row,zone=name,width=sum(keep),nref=sum(ref),nCG=sum(cg),nCG5=sum(high))
  members <- list(ref=site$ref[ref],CG=site$ref[cg],coverage=site$ref[ref & site$coverage])
  for (j in seq_len(ncol(depth))) {
    suffix <- j-1L
    out[[paste0("cov",suffix)]] <- sum(depth[,j])
    out[[paste0("mod",suffix)]] <- sum(site$raw[cg,j,"T"])
    for (mark in c("M","H","T")) {
      fraction <- 100*site$raw[cg,j,mark]/depth[,j]
      out[[paste0(mark,suffix)]] <- mean(fraction)
    }
    out[[paste0("T5_",suffix)]] <- if (any(high)) mean(fraction[high]) else NA_real_
  }
  for (ctx in c("CAC","CC","other_CA","CTC")) {
    use <- keep & site$motif==ctx
    members[[ctx]] <- site$position[use]
    out[[paste0("n",ctx)]] <- sum(use)
    for (gt in c("ctrl","mut"))
      out[[paste(ctx,gt,sep="_")]] <- if (any(use)) 100*mean(site$em[use,gt]) else NA_real_
  }
  out$extra_CGs_without_legacy <- sum(ref & site$coverage)-sum(cg)
  list(averages=out,positions=members)
}
