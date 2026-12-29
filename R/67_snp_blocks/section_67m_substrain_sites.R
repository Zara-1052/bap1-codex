# 67_snp_blocks/section_67m_substrain_sites.R
# Is the Bap1 region B6J, B6N or a 129-like chromosome?
# Unit    One SNP with positive REF+ALT depth, then a library or 10 Mb bin.
# Inputs  Full 67d strain masks and 67f sparse counts, 67b libraries.
# Outputs 67_snp_blocks/from_sites/{b6n_private_sites_by_library.tsv,b6n_private_sites_by_10mb.tsv.gz,
#         b6n_sites_near_bap1.tsv,ancestry_depth.tsv,site_background.tsv,panel_support.tsv}.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67m_substrain_sites.R

source("shared/precision.R")
source("67_snp_blocks/b6n_private_sites.R")
panel <- read.delim("67_snp_blocks/mgp_files.tsv")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
chromosomes <- paste0("chr",c(1:19,"X"))
location <- "67_snp_blocks"
out <- file.path(location,"from_sites")
paths <- file.path(location,"sites",paste0(chromosomes,".rds"))
files <- file.path(location,"counts",paste0(libraries$lib,".rds"))
if (!all(file.exists(c(paths,files)))) stop("Missing 67d/f data. Use 67m2–m5 on retained positions and aggregate inputs.")
dir.create(out,showWarnings=FALSE)
sites <- do.call(rbind,lapply(paths,readRDS))
bits <- setNames(bitwShiftL(1L,seq_len(nrow(panel))-1L),panel$strain)
data.table::setDTthreads(1L)

# 1. A private site has just the C57BL/6NJ bit. Unlike a classical
# donor site it does not contribute to the 67g ancestry score.
b6n <- sites$mask==bits[["C57BL_6NJ"]]
private <- b6n & !sites$labN
near <- with(sites,private & ci==13L & pos0>=26000000L & pos0<37000000L)
keep <- !sites$labN & !sites$refsus
mask129 <- sum(bits[c("129S1_SvImJ","129P2_OlaHsd","129S5SvEvBrd")])
region <- with(sites,ci==13L & pos0>=30000000L & pos0<32000000L)
informative <- region & keep & bitwAnd(sites$mask,mask129)>0L
counts <- data.frame(b6n_private=sum(b6n),usable=sum(private),near_bap1=sum(near),
  informative_129=sum(informative),without_b6sub=sum(informative & !sites$b6sub_alt))
print(counts)
write_precise(counts,file.path(out,"panel_support.tsv"))

# 2. Cap each B6N site's contribution at 10 observations. Use the
# uncapped totals for the local read-support and 129 power checks.
# The background threshold excludes only the two original masks.
summaries <- bins <- focus <- local <- background <- list()
for (i in seq_len(nrow(libraries))) {
  x <- readRDS(files[i])
  j <- x$index
  total <- x$ref+x$alt
  eligible <- private[j] & total>0L
  selected <- j[eligible]
  d <- data.frame(chrom=chromosomes[sites$ci[selected]+1L],pos0=sites$pos0[selected],
                  ref=x$ref[eligible],alt=x$alt[eligible])
  capped <- summarize_b6n(d,libraries[i,])
  summaries[[i]] <- capped$library
  bins[[i]] <- capped$bins

  z <- which(near[j] & total>0L)
  if (length(z)) {
    focus[[i]] <- data.frame(lib=libraries$lib[i],genotype=libraries$genotype[i],
      pos=sites$pos0[j[z]]+1L,ref=x$ref[z],alt=x$alt[z])
  }
  q <- informative[j] & total>0L
  local[[i]] <- data.frame(lib=libraries$lib[i],genotype=libraries$genotype[i],
    sites_with_reads=sum(q),reads=sum(total[q]),alt_reads=sum(x$alt[q]))
  use <- keep[j]
  ref <- sum(x$ref[use])
  alt <- sum(x$alt[use])
  oth <- sum(x$oth[use])
  background[[i]] <- data.frame(lib=libraries$lib[i],ref,alt,oth,other_base_rate=oth/(ref+alt+oth))
  cat(libraries$lib[i],sum(eligible),"private B6N sites and",sum(q),"local 129 sites\n")
}

# 3. Carry full precision. Also retain the 4-digit interface into
# the historical library-level comparison and chromosomal summary.
by_library <- do.call(rbind,summaries)
by_bin <- do.call(rbind,bins)
saveRDS(list(library=by_library,bins=by_bin),file.path(out,"b6n_unrounded.rds"))
write_precise(by_library,file.path(out,"b6n_private_sites_by_library.tsv"),digits=4)
write_precise(by_bin,file.path(out,"b6n_private_sites_by_10mb.tsv.gz"),digits=4)
write_precise(do.call(rbind,focus),file.path(out,"b6n_sites_near_bap1.tsv"))
write_precise(do.call(rbind,local),file.path(out,"ancestry_depth.tsv"))
write_precise(do.call(rbind,background),file.path(out,"site_background.tsv"))
cat("Saved substrain measurements in",out,"\n")
