# 48_inside_genes/section_48e_block_measurements.R
# Which CpGs can be compared inside 25 kb segments of the same coding gene?
# Unit: one block of retained gene sequence, one pool and one coverage rule.
# Inputs: Polycomb block and piece coordinates, 01b/c integer counts, 04a
# reference mask, 46f/g cortical measurements, 53e–f flanks and 54b cortex.
# Outputs: 48_inside_genes/blocks/chr*.rds, sites/chr*.rds, dna.rds,
# block_definitions.rds, polycomb_reference.tsv, support.tsv and files.tsv
# Working directory: research/R
# Rscript 48_inside_genes/section_48e_block_measurements.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/geo_records.R")
source("48_inside_genes/block_dyads.R")
poly <- Sys.getenv("BAP1_BLOCK_SOURCE","../investigations/polycomb/results")
out <- Sys.getenv("BAP1_BLOCK_OUTPUT","48_inside_genes/blocks")
dir.create(file.path(out,"sites"),recursive=TRUE,showWarnings=FALSE)
auto <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
stems <- c("me1_blocks_positions","me1_blocks_parts","within_orientation_initial_pairs",
          "within_orientation_initial_weights","coding_methyl_forms")
files <- file.path(poly,paste0(stems,".tsv.gz"))
inputs <- data.frame(file=basename(files),bytes=file.size(files),sha256=vapply(files,file_sha,""))
blocks <- data.table::fread(files[1],data.table=FALSE)
pieces <- data.table::fread(files[2],data.table=FALSE) %>% arrange(chrom,start)
pools <- dna_pools()
validate_li_gu()
stopifnot(identical(pools$stage,rep(c("P12","adult"),each=8L)),
          identical(pools$condition,rep(rep(c("control","mutant"),each=4L),2L)),
          identical(pools$sex,rep(c("female","female","male","male"),4L)))

# 1. Each retained block spans 25 kb and has at least 20 kb after
# removing sequence shared by genes. The two outer blocks are in
# the measurement table even though the primary model is internal.
stopifnot(!anyDuplicated(blocks$block),!anyDuplicated(blocks[c("id","ordinal")]),
          all(blocks$eligible),all(blocks$end-blocks$start==25000L),all(blocks$bp>=20000L),
          setequal(pieces$block,blocks$block),all(pieces$end-pieces$start==pieces$bp))
parent <- match(pieces$block,blocks$block)
stopifnot(all(pieces$chrom==blocks$chrom[parent]),all(pieces$id==blocks$id[parent]),
          all(pieces$start>=blocks$start[parent]),all(pieces$end<=blocks$end[parent]),
          all(rowsum(pieces$bp,parent)[,1]==blocks$bp))
masks <- blocked_intervals()
for (name in names(masks)) blocks[[name]] <- overlaps_bed(blocks,masks[[name]])
print(colSums(blocks[c("gap","cre","artifact")]))
print(filter(blocks,name=="Xkr4") %>% select(id,chrom,start,end,strand,ordinal,internal,bp) %>% head(4))
write_precise(inputs,file.path(out,"polycomb_reference.tsv"))
saveRDS(list(blocks=blocks,pieces=pieces),file.path(out,"block_definitions.rds"))

# 2. Assign by the zero-based C even when the paired G falls at
# the excluded end. Matching a dyad requires a positive denominator
# and the original common-site flag in all sixteen lab pools.
measure_blocks <- function(chr) {
  x <- blocks[blocks$chrom==chr, ]
  part <- pieces[pieces$chrom==chr, ]
  raw <- common_dyads(chr,pools)
  words <- readRDS(file.path("53_sequence/grid",paste0(chr,".rds")))
  stopifnot(identical(words$pos,raw$pos))
  member <- block_membership(part,x,raw$pos)
  member$block <- x$block[member$parent]
  ref <- site_bounds(raw$reference,part$start,part$end)$n
  total <- rowsum(ref,match(part$block,x$block))
  stopifnot(all(total[,1]==round(x$CG*x$bp)))
  pos <- member$position
  i <- member$index
  depth <- raw$depth[i, ,drop=FALSE]
  counts <- lapply(raw$counts[c("total","mc","hmc")],function(x) x[i, ,drop=FALSE])
  names(counts) <- c("T","M","H")
  cortex <- cortex_at_blocks(chr,pos,raw$reference,i)
  member$depth5 <- rowSums(depth<5)==0L
  member$visible <- visible_dyads(read_visibility(chr),pos)
  member$P39 <- cortex$P39
  member$tissues <- cortex$tissues
  saveRDS(member,file.path(out,"sites",paste0(chr,".rds")))

  # 3. First average percentages across individual CpGs. The pooled
  # alternative divides summed counts per pool by summed read depth.
  # For P39 and tissues, also retain the public measurements at
  # exactly these positions, independently of the lab contrast.
  use <- rep(TRUE,nrow(member))
  rules <- list(all=use,depth5=member$depth5,visible=member$visible,
                pooled=use,P39=member$P39,tissues=member$tissues)
  values <- summary <- list()
  for (mode in names(rules)) {
    take <- which(rules[[mode]])
    parent <- member$parent[take]
    n <- tabulate(parent,nrow(x))
    exposure <- block_sums(depth[take, ,drop=FALSE],parent,nrow(x))
    forms <- lapply(counts,function(numerator) {
      y <- 100*numerator[take, ,drop=FALSE]
      if (mode=="pooled") {
        z <- block_sums(y,parent,nrow(x))/exposure
      } else {
        z <- block_sums(y/depth[take, ,drop=FALSE],parent,nrow(x))/n
      }
      z[n==0, ] <- NA_real_
      z
    })
    lab <- do.call(cbind,forms)[,as.vector(t(matrix(1:48,nrow=16)))]
    colnames(lab) <- pool_columns
    stopifnot(all(complete.cases(lab)==(n>0)),min(lab,na.rm=TRUE)>=0,max(lab,na.rm=TRUE)<=100.00001)
    tab <- data.frame(lab,block=x$block,mode,n,mean_depth=rowMeans(exposure))
    if (mode %in% c("P39","tissues")) {
      public <- if (mode=="P39") cortex$li else cortex$all
      stopifnot(all(is.finite(public[take, ])))
      means <- block_sums(public[take, ,drop=FALSE],parent,nrow(x))/n
      means[n==0, ] <- NA_real_
      tab <- cbind(tab,means)
    }

    # Recheck two different blocks by testing each retained piece
    # directly, including the most densely observed block.
    nonzero <- which(n>0L)
    for (j in c(which.max(n),nonzero[length(nonzero)%/%2L+1L])) {
      included <- rep(FALSE,length(pos))
      for (k in which(part$block==x$block[j]))
        included <- included | (pos>=part$start[k] & pos<part$end[k])
      keep <- included & rules[[mode]]
      stopifnot(sum(keep)==n[j])
      for (form in names(counts)) {
        y <- counts[[form]][keep, ,drop=FALSE]
        d <- depth[keep, ,drop=FALSE]
        check <- if (mode=="pooled") 100*colSums(y)/colSums(d) else colMeans(100*y/d)
        stopifnot(max(abs(check-forms[[form]][j, ]))<1e-9)
      }
    }
    values[[mode]] <- tab
    summary[[mode]] <- data.frame(chrom=chr,mode,blocks=nrow(x),dyads=sum(n),minimum=min(n),
                median=median(n),zero=sum(n==0),n20=sum(n>=20))
  }
  path <- file.path(out,paste0(chr,".rds"))
  prepared <- bind_rows(values)
  saveRDS(prepared,path)
  cat(chr,nrow(x),"blocks,",length(pos),"common CpGs\n")
  list(qc=bind_rows(summary),standard=prepared[prepared$mode=="all", ],
       receipt=data.frame(chrom=chr,bytes=file.size(path),sha256=file_sha(path)))
}
parts <- parallel::mclapply(auto,measure_blocks,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",parts[[bad[1]]])
collect <- function(field) bind_rows(lapply(parts,"[[",field))
qc <- collect("qc")
print(qc %>% group_by(mode) %>% summarise(across(c(blocks,dyads,zero,n20),sum)))
annotations <- blocks %>% select(id,name,chrom,start,end,block,internal,ordinal,bp,gap,cre,artifact)
dna <- left_join(annotations,collect("standard"),by="block",relationship="one-to-one")
stopifnot(identical(dna$block,blocks$block),!anyNA(dna$n),all(inputs$sha256==vapply(files,file_sha,"")))
saveRDS(dna,file.path(out,"dna.rds"))
write_precise(qc,file.path(out,"support.tsv"))
write_precise(collect("receipt"),file.path(out,"files.tsv"))
cat(nrow(dna),"blocks in",out,"\n")
