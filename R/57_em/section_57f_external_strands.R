# 57_em/section_57f_external_strands.R
# Can external ages and chemical assays be joined to exactly the submitted EM dyads?
# Unit: an original panel row, with age-, library- and strand-specific counts.
# Inputs: 53e–f grids, 56a and d–f counts, 58a totals, 62k Laas and 68d nanopore.
# Outputs: tables/reference_P39.rds, links_P39.tsv and optional younger cortical panel Li0.rds.
# Working directory: research/R
# Rscript 57_em/section_57f_external_strands.R

source("57_em/strand_model.R")
panel <- readRDS("56_direction/tables/em_panel.rds")
meta <- read.delim("45_acquisition/tables/TAB_sources.tsv")
direction <- "56_direction"
cortical <- readRDS(file.path(direction,"tables/links_Li.rds"))
merged <- readRDS("58_evoc/request/merged.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Recover the exact index on each chromosome by matching the
# forward C, then check both context codes. A failed cross-assembly
# match stays in the panel with its own indicator.
locate <- function(chr) {
  i <- which(panel$chrom==chr)
  grid <- read_words(chr)
  exact <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))
  ix <- match(panel$pos0[i],grid$pos)
  stopifnot(!anyNA(ix),all(grid$codes[ix]==panel$code[i]),all(grid$shifted[ix]==panel$shift[i]))
  mapped <- read_nano_map(chr)
  stopifnot(all(mapped$pos10==grid$pos))
  nano <- array(0L,c(length(i),4L,2L,7L))
  for (j in 1:4) nano[,j,,] <- read_nano_count(chr,nano_ids[j])[ix,,,drop=FALSE]
  stopifnot(all(nano[mapped$strand[ix]==0,,,,drop=FALSE]==0))
  external <- readRDS(file.path("62_mixture_critique/tables/mapped",paste0(chr,".rds")))
  stopifnot(all(external$pos10==grid$pos),all(external$ages==c("P7","P21")))
  cat(chr,length(ix),"dyads aligned\n")
  list(i=i,index=ix,same9=exact[ix],nano=nano,laas=external$counts[ix,,,drop=FALSE])
}
by_chr <- parallel::mclapply(autosomes,locate,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chr,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",by_chr[[bad[1]]])
names(by_chr) <- autosomes
n <- nrow(panel)
index <- integer(n)
same9 <- logical(n)
nano <- array(0L,c(n,4,2,7))
laas <- array(0L,c(n,2,2))
for (record in by_chr) {
  i <- record$i
  index[i] <- record$index
  same9[i] <- record$same9
  nano[i,,,] <- record$nano
  laas[i,,] <- record$laas
}

# 2. Keep four WGBS specimens. Sum the two technical TAB lanes
# within each specimen, independently for each strand and count.
one_library <- function(id) {
  x <- readRDS(file.path(direction,paste0(id,".rds")))
  out <- array(0L,c(n,2,2))
  for (chr in autosomes) {
    record <- by_chr[[chr]]
    out[record$i,,] <- x[[chr]][record$index,,,drop=FALSE]
  }
  out
}
raw <- parallel::mclapply(meta$gsm,one_library,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(raw,is.array,TRUE)),all(meta$assay==rep(c("WGBS","TAB","TAB"),4)),
          all(meta$technical==rep(0:2,4)))
WGBS <- TAB <- array(0L,c(n,4,2,2))
for (j in 1:4) {
  i <- 3L*j-2L
  WGBS[,j,,] <- raw[[i]]
  TAB[,j,,] <- raw[[i+1L]]+raw[[i+2L]]
}

# 3. Recreate the original P39 registry. The optional P0 extension
# does not enter the P39 comparisons and is saved separately.
stopifnot(all(dim(cortical)==c(n,12,2,2)),all(dim(merged)==c(n,16,5)))
registry <- list(pos=panel$pos0,index=index-1L,chrom=match(panel$chrom,autosomes),
         same_mm9=same9,nano=nano,evo=merged[,,1:4],laas=laas,WGBS=WGBS,TAB=TAB,Li39=cortical[,1:4,,])
support <- data.frame(chrom=panel$chrom,dyads=1L,same9=as.integer(same9),
    same_WGBS=as.integer(apply(WGBS[,,,2],1,min)>0),
    same_Li=as.integer(apply(registry$Li39[,,,2],1,min)>0),
    same_nano=as.integer(apply(nano[,,,1]+nano[,,,2]+nano[,,,3],1,min)>=5),
    same_laas=as.integer(pmin(laas[,1,2],laas[,2,2])>=5))
counts <- data.frame(chrom=autosomes,rowsum(support[-1],support$chrom,reorder=FALSE))
print(counts)
saveRDS(registry,file.path(em_tables,"reference_P39.rds"))
saveRDS(cortical[,5:12,,],file.path(em_tables,"Li0.rds"))
write_precise(counts,file.path(em_tables,"links_P39.tsv"))
cat(n,"sites with separate coverage indicators in",em_tables,"\n")
