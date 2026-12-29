# 67_snp_blocks/section_67d_union.R
# Which strain-specific SNPs are consistent with full mm10 and visible in the lab reference?
# Unit    A strain call at one genomic base, then an ordered union position.
# Inputs  67a verified VCFs in MGP_VCF_DIR, full and hard-masked mm10 FASTAs.
# Outputs 67_snp_blocks/sites/chr*.rds, tables/strain_summary.tsv and site_filter_counts.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67d_union.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("67_snp_blocks/strain_sites.R")
panel <- read.delim("67_snp_blocks/mgp_files.tsv")
folder <- Sys.getenv("MGP_VCF_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"mgp"))
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
full <- file.path(work,"reference_data/mm10_full/mm10.fa")
masked <- Sys.getenv("BAP1_LAB_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
tables <- "67_snp_blocks/tables"
out <- "67_snp_blocks/sites"
chromosomes <- c(as.character(1:19),"X")
files <- file.path(folder,panel$filename)
data.table::setDTthreads(1L)
ok <- file.exists(files) & file.size(files)==panel$bytes
if (!all(ok)) {
  print(panel[!ok,c("filename","bytes","md5")])
  stop("Full VCF selection requires all 13 MGP files in ",folder,
       ". The independent BAM audit in 67e and the supplied window analysis can proceed without them.")
}
stopifnot(identical(unname(tools::md5sum(files)),panel$md5))
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 1. The primary strain bits follow 67a. Two C57BL substrains do not
# count as classical donor candidates. A site ALT in both may reflect
# a B6J reference issue. Its call is stored but excluded downstream.
bits <- setNames(bitwShiftL(1L,seq_len(nrow(panel))-1L),panel$strain)
b6 <- c("C57BL_6NJ","C57BL_10J")
classical <- setdiff(panel$strain,b6)
v_order <- c(classical,b6)
v_bits <- setNames(bitwShiftL(1L,seq_along(v_order)-1L),v_order)
# Retain both positional and named GT/FI parsing decisions. The two
# source programs use different bit orderings for their strain panels.
parts <- vector("list",nrow(panel))
metrics <- list()
for (i in seq_len(nrow(panel))) {
  strain <- panel$strain[i]
  x <- read_strain(files[i],bits[[strain]],chromosomes)
  metrics[[strain]] <- data.frame(strain,positional=sum(x$positional),named=sum(x$named),
                                   disagreement=sum(x$positional!=x$named))
  parts[[i]] <- split(x,by="ci",keep.by=FALSE)
  cat(strain,nrow(x),"selected calls,",metrics[[strain]]$disagreement,"parser differences\n")
}
write_precise(do.call(rbind,metrics),file.path(tables,"strain_calls.tsv"))

# 2. Build each chromosome from its strain-specific records. Validate
# reference bases before applying any analysis-specific masks.
tally <- exclusions <- list()
summary <- data.frame(strain=panel$strain,sites_in_union=0,private_sites=0)
for (ci in seq_along(chromosomes)-1L) {
  chr <- paste0("chr",chromosomes[ci+1L])
  rows <- rbindlist(lapply(parts,function(x) x[[as.character(ci)]]))
  candidate <- combine_strains(rows,"positional")
  verifier <- combine_strains(rows,"named")
  if (!identical(candidate,verifier)) {
    # Use separate columns in case one parser omitted a call. Keep the
    # discrepancy visible before using either set in a genome-wide scan.
    mismatch <- merge(candidate,verifier,by="pos1",all=TRUE,suffixes=c("_first","_named"))
    mismatch <- subset(mismatch,is.na(ref_first) | is.na(ref_named) | ref_first!=ref_named |
                       alt_first!=alt_named | mask_first!=mask_named | conflict_first!=conflict_named)
    write_precise(mismatch,file.path(tables,paste0(chr,"_parser_disagreement.tsv")))
    stop("Unequal panel in ",chr," first difference at ",mismatch$pos1[1])
  }
  d <- candidate[!candidate$conflict,]
  reference <- sequence_bases(full,chr,d$pos1)
  lab <- sequence_bases(masked,chr,d$pos1)
  mismatch <- reference!=d$ref
  if (mean(mismatch)>.001) stop("Coordinate or reference error at ",chr," ",d$pos1[which(mismatch)[1]])
  d$labN <- lab=="N"
  d$refsus <- bitwAnd(d$mask,sum(bits[b6]))==sum(bits[b6])
  d$b6sub_alt <- bitwAnd(d$mask,sum(bits[b6]))!=0L
  d$n_classical <- bit_count(d$mask,bits[classical])
  d$v_mask <- integer(nrow(d))
  for (strain in names(bits)) {
    d$v_mask <- d$v_mask+as.integer(bitwAnd(d$mask,bits[[strain]])!=0L)*v_bits[[strain]]
  }
  exclusions[[chr]] <- data.frame(chrom=rep(chr,sum(candidate$conflict)+sum(mismatch)),pos1=c(candidate$pos1[candidate$conflict],d$pos1[mismatch]),
    reason=c(rep("allele conflict",sum(candidate$conflict)),rep("REF mismatch",sum(mismatch))))[,
      c("chrom","pos1","reason")]
  d <- d[!mismatch,]
  d$pos0 <- d$pos1-1L
  d$ci <- ci
  if (any(diff(d$pos0)<=0)) stop("Duplicate position in ",chr)
  for (i in seq_along(bits)) {
    summary$sites_in_union[i] <- summary$sites_in_union[i]+sum(bitwAnd(d$mask,bits[i])!=0L)
    summary$private_sites[i] <- summary$private_sites[i]+sum(d$mask==bits[i])
  }
  tally[[chr]] <- data.frame(chrom=chr,union=nrow(candidate),conflicts=sum(candidate$conflict),
    mismatched=sum(mismatch),stored=nrow(d),labN=sum(d$labN),refsus=sum(d$refsus),
    usable=sum(!d$labN & !d$refsus & d$n_classical>0))
  saveRDS(d,file.path(out,paste0(chr,".rds")))
  cat(chr,nrow(d),"verified sites,",sum(d$labN),"hard masked\n")
}
write_precise(summary,file.path(tables,"strain_summary.tsv"))
write_precise(do.call(rbind,tally),file.path(tables,"site_filter_counts.tsv"))
write_precise(do.call(rbind,exclusions),file.path(tables,"allele_exclusions.tsv.gz"))
print(summary)
cat("Stored ordered sites under",out,"\n")
