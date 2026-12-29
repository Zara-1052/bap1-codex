# 67_snp_blocks/section_67k11_observation_units.R
# Are repeated RNA observations at nearby DNA-supported positions distinct reads?
# Unit    One qualifying RNA alignment, position and query name in chr8:44–69 Mb.
# Inputs  67k4 possible allele positions, 67b BAMs and 67k3 mutant carrier identities.
# Outputs 67_snp_blocks/tables/ase_{alignment_sites,raw_depth,masked_sites}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67k11_observation_units.R

suppressPackageStartupMessages(library(GenomicAlignments))
source("shared/precision.R")
source("63_chromatin_identity/bap1_fragments.R")
out <- "67_snp_blocks/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
calls <- read.delim(file.path(out,"rna_carriers.tsv"))
carriers <- unique(subset(calls,genotype=="mut" & carrier)$lib)
rna <- libraries[match(carriers,libraries$lib),]
sites <- read.delim(file.path(out,"ase_possible_sites.tsv"))
chr <- "chr8"
masked <- Sys.getenv("BAP1_LAB_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
stopifnot(!anyDuplicated(sites$pos0),all(rna$sorted))
target <- IRanges(sites$pos0+1L,width=1L)
sites$masked_N <- as.character(Rsamtools::scanFa(masked,GRanges(chr,target)))=="N"
print(table(sites$masked_N))
write_precise(sites,file.path(out,"ase_masked_sites.tsv"))

# 1. Keep the first eligible record for each duplicate key. Reading
# from the start of chr8 preserves the choice for spliced alignments
# whose first exon lies upstream of the requested region.
aligned_bases <- function(library) {
  fields <- c("qname","flag","mapq","pos","mpos","mrnm","cigar","qwidth","seq","qual")
  x <- scan_interval(library$bam,chr,0L,69000000L,fields)
  keep <- bitwAnd(x$flag,3852L)==0L & bitwAnd(x$flag,2L)>0L & x$mapq>=30L
  j <- which(keep)
  key <- data.table::data.table(start=x$pos[j],mate=x$mpos[j],bits=bitwAnd(x$flag[j],240L))
  j <- j[!duplicated(key)]
  right <- x$pos[j]+cigarWidthAlongReferenceSpace(x$cigar[j])-1L
  j <- j[right>44000000L]

  # 2. M, = and X consume one reference base for every query base.
  # Insertions, deletions, clipping and N operations shift the offsets.
  # Match candidate coordinates only to the aligned portions.
  ops <- c("M","=","X")
  ref <- cigarRangesAlongReferenceSpace(x$cigar[j],pos=x$pos[j],ops=ops)
  query <- cigarRangesAlongQuerySpace(x$cigar[j],ops=ops)
  stopifnot(identical(elementNROWS(ref),elementNROWS(query)))
  block_read <- rep(j,elementNROWS(ref))
  ref <- unlist(ref,use.names=FALSE)
  query <- unlist(query,use.names=FALSE)
  overlap <- findOverlaps(target,ref)
  i <- queryHits(overlap)
  b <- subjectHits(overlap)
  k <- block_read[b]
  at <- start(query)[b]+start(target)[i]-start(ref)[b]
  base <- substring(as.character(x$seq[k]),at,at)
  quality <- utf8ToInt(paste0(substring(as.character(x$qual[k]),at,at),collapse=""))-33L
  stopifnot(length(quality)==length(i))

  # 3. Reproduce the historical read-two exclusion using read two's
  # query length, even though an N operation can make the true mate
  # span much longer. Record the alignment ordinal as well as qname.
  second <- bitwAnd(x$flag[k],128L)>0L
  mate <- x$mrnm[k]==chr & start(target)[i]>=x$mpos[k] & start(target)[i]<x$mpos[k]+x$qwidth[k]
  use <- quality>=20L & !(second & mate) & (base==sites$ref[i] | base==sites$alt[i])
  data.frame(lib=library$lib,alignment=k[use],template=x$qname[k[use]],second=second[use],
    pos0=sites$pos0[i[use]],base=base[use],alt=base[use]==sites$alt[i[use]],
    quality=quality[use],masked_N=sites$masked_N[i[use]],cigar=x$cigar[k[use]])
}
observed <- parallel::mclapply(seq_len(nrow(rna)),function(i) aligned_bases(rna[i,]),mc.cores=workers)
bad <- which(!vapply(observed,is.data.frame,TRUE))
if (length(bad)) stop(rna$lib[bad[1]]," ",observed[[bad[1]]])
records <- do.call(rbind,observed)
print(head(records))
write_precise(records,file.path(out,"ase_alignment_sites.tsv"))

# 4. A read that crosses two sites contributes two observations to
# the site-pooled total. A read pair can contribute still more.
# Count distinct query names within libraries only.
tally <- function(x) {
  data.frame(observations=nrow(x),alt=sum(x$alt),alignments=nrow(unique(x[c("lib","alignment")])),
             templates=nrow(unique(x[c("lib","template")])))
}
sizes <- rbind(all=tally(records),masked=tally(subset(records,masked_N)),
               unmasked=tally(subset(records,!masked_N)))
print(sizes)
write_precise(data.frame(group=rownames(sizes),sizes),file.path(out,"ase_raw_depth.tsv"))
cat("Saved alignment and template support in",out,"\n")
