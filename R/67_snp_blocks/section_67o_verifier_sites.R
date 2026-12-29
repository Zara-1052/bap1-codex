# 67_snp_blocks/section_67o_verifier_sites.R
# How do the shared, private and regional masks used in the independent pileups differ?
# Unit    A 1-based union SNP and its possible 0-based BED targets.
# Inputs  67d chromosome panels or the retained empirical 67k11 DNA-supported positions.
# Outputs 67_snp_blocks/pileup/{candidates,full}/ BEDs, ordered alleles and selector counts.
# From research/R run   Rscript 67_snp_blocks/section_67o_verifier_sites.R

source("shared/precision.R")
source("67_snp_blocks/pileup_sites.R")
source("67_snp_blocks/strain_sites.R")
screen <- Sys.getenv("SNP_PILEUP_PANEL","candidates")
stopifnot(screen %in% c("candidates","full"))
root <- "67_snp_blocks"
out <- file.path(root,"pileup",screen)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
panel <- read.delim(file.path(root,"mgp_files.tsv"))
bits <- review_order(panel)
data.table::setDTthreads(1L)

# 1. Keep the missing-panel route separate. It tests allele decoding
# and duplicate effects on possible RNA-informative chr8 sites. It
# cannot supply missing strain memberships or substitute for k6.
if (screen=="candidates") {
  x <- read.delim(file.path(root,"tables","ase_masked_sites.tsv"))
  target <- data.frame(chrom="chr8",pos1=x$pos0+1L,ref=x$ref,alt=x$alt,labN=x$masked_N)
  targets <- list(all_candidates=target,unmasked_candidates=subset(target,!labN))
  print(table(target$labN))
} else {
  # 2. For an available full panel confirm the verifier's independent
  # classical-first mask against the stored strain multiplicities.
  # The verifier sorted chromosome names lexicographically.
  chromosomes <- sort(paste0("chr",c(1:19,"X")),method="radix")
  folder <- file.path(root,"sites")
  targets <- list()
  for (chr in chromosomes) {
    d <- sites_for_review(folder,chr)
    k <- bit_count(d$mask,bits[1:11])
    b6 <- bitwAnd(d$mask,sum(bits[12:13]))>0L
    stopifnot(all(d$n_classical==k),all(d$b6sub_alt==b6),all(diff(d$pos1)>0L))
    include <- review_targets(d,bits)
    for (name in names(include)) {
      subset <- d[include[[name]],]
      targets[[name]] <- rbind(targets[[name]],subset)
    }

    # The site-availability table near the Cre locus counted classical
    # membership before excluding either B6 substrain. Keep this
    # distinction from the actual shared11 and k6 selectors.
    if (chr=="chr8") {
      z <- d[d$pos1>40e6 & d$pos1<=52e6,]
      z$mb <- (z$pos1-1L)%/%1000000L
      counts <- do.call(rbind,lapply(split(z,z$mb),function(x)
        with(x,data.frame(mb=mb[1],union=nrow(x),union_notlabN=sum(!labN),
          n_classical_ge6=sum(n_classical>=6),shared11=sum(n_classical==11),
          shared11_notlabN=sum(n_classical==11 & !labN),ge6_notlabN=sum(n_classical>=6 & !labN),
          k6_in_pileup=sum(n_classical>=6 & !labN & !b6sub_alt)))))
      print(counts)
      write_precise(counts,file.path(out,"gap_counts.tsv"))
    }
    cat(chr,nrow(d),"union sites before filtering\n")
  }
}

# 3. A 1-based SNP at position p needs the BED interval [p-1,p).
# Preserve the reference and alternate base beside each BED file.
sizes <- list()
for (name in names(targets)) {
  d <- targets[[name]]
  stopifnot(!anyDuplicated(d[c("chrom","pos1")]))
  bed <- data.frame(chrom=d$chrom,start=d$pos1-1L,end=d$pos1)
  data.table::fwrite(bed,file.path(out,paste0(name,".bed")),sep="\t",col.names=FALSE)
  saveRDS(d,file.path(out,paste0(name,".rds")))
  sizes[[name]] <- data.frame(panel=name,positions=nrow(d),chromosomes=length(unique(d$chrom)))
}
sizes <- do.call(rbind,sizes)
print(sizes)
write_precise(sizes,file.path(out,"positions.tsv"))
cat("Saved SNP intervals and allele labels to",out,"\n")
