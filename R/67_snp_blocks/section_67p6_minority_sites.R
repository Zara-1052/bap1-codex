# 67_snp_blocks/section_67p6_minority_sites.R
# Can SNPs shared by fewer classical strains recover observations in the 44–49 Mb gap?
# Unit    A chr8 SNP in one library, then a genotype, known strain or library-segment.
# Inputs  67o2 full unmasked regional observations, 67h animal identities and 67b libraries.
# Outputs 67_snp_blocks/regional_from_sites/{gap_44_49,gap_44_49_private,gap_44_49_per_library}.tsv
#         and gap_sites.rds for the exploratory half-Mb comparison.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67p6_minority_sites.R

source("shared/precision.R")
source("67_snp_blocks/pileup_sites.R")
source("67_snp_blocks/review_calls.R")
input <- "67_snp_blocks/pileup/full/counts/regional_positions"
out <- "67_snp_blocks/regional_from_sites"
bits <- review_order(read.delim("67_snp_blocks/mgp_files.tsv"))
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
animals <- read.delim("67_snp_blocks/tables/animals.tsv")
labels <- animal_labels(libraries,animals)
if (!dir.exists(input)) stop("Full strain counts missing. See 67p7 for analysis from retained segment totals.")
data.table::setDTthreads(1L)
dir.create(out,showWarnings=FALSE)
sites <- review_sites(input,libraries$lib)
chr8 <- subset(sites,chrom=="chr8" & pos1>43e6 & pos1<=50.5e6 & !labN)
chr8$genotype <- labels$genotype[match(chr8$lib,labels$lib)]

# 1. First pool observations without excluding either B6 substrain.
# Class zero marks alternate B6 alleles only. A position can appear
# in both genotypes, even if many libraries have zero coverage there.
d <- subset(chr8,pos1>44e6 & pos1<=49e6 & n>0L)
d$cls <- cut(d$n_classical,c(-1L,0L,2L,5L,11L),labels=c("0 (B6sub only)","1-2","3-5","6-11"))
distinct <- function(x) length(unique(x))
grouped <- aggregate(cbind(nalt,n)~cls+genotype,d,sum)
grouped$alt_frac <- grouped$nalt/grouped$n
grouped$sites <- aggregate(pos1~cls+genotype,d,distinct)$pos1
grouped <- grouped[order(grouped$cls,grouped$genotype),]
print(grouped)
write_precise(grouped,file.path(out,"gap_44_49.tsv"))

# 2. Match the entire bit vector to find sites private to one strain.
# Keep all genotypes, including the developmental libraries.
private <- do.call(rbind,lapply(names(bits)[1:11],function(strain) {
  y <- d[d$mask==bits[[strain]],]
  if (!nrow(y)) return(NULL)
  tally <- aggregate(cbind(nalt,n)~genotype,y,sum)
  data.frame(strain,genotype=tally$genotype,sites=aggregate(pos1~genotype,y,distinct)$pos1,
             alt=tally$nalt,reads=tally$n)
}))
print(private)
write_precise(private,file.path(out,"gap_44_49_private.tsv"))

# 3. The follow-up test changed the denominator. Exclude every
# site ALT in a B6 substrain. Use one through five classical strains,
# and cap each library/site at 20 observations before pooling.
candidate <- capped_sites(subset(chr8,!b6sub_alt & n_classical>=1L))
saveRDS(candidate,file.path(out,"gap_sites.rds"))
minority <- subset(candidate,n_classical<=5L)
segments <- data.frame(segment=c("43-44","44-46","46-48","48-49.66","44-49.66"),
                       lo=c(43,44,46,48,44)*1e6,hi=c(44,46,48,49.66,49.66)*1e6)
library_counts <- lapply(seq_len(nrow(labels)),function(i) {
  x <- subset(minority,lib==labels$lib[i])
  do.call(rbind,lapply(seq_len(nrow(segments)),function(j) {
    use <- x$pos1>segments$lo[j] & x$pos1<=segments$hi[j]
    a <- sum(x$a[use])
    depth <- sum(x$nn[use])
    data.frame(labels[i,],segment=segments$segment[j],alt=sum(x$nalt[use]),reads=sum(x$n[use]),
               alt_frac_capped=if (depth) a/depth else NA_real_,reads_capped=depth)
  }))
})
measurements <- do.call(rbind,library_counts)
print(subset(measurements,lib=="ATACmut1"))
write_precise(measurements,file.path(out,"gap_44_49_per_library.tsv"))
cat("Saved uncapped class summaries and capped minority-site measurements in",out,"\n")
