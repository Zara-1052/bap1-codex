# 67_snp_blocks/section_67l7_carrier_cases.R
# How sensitive are the key chr8 tests to animal grouping and the ATACmut1 mixture?
# Unit    One putative animal per Mb, with explicit conditional alternatives.
# Inputs  67h membership and consensus, 67i tests and pairwise comparisons.
# Outputs 67_snp_blocks/tables/{chr8_cases,ring_pair_discordance,linked_identity}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67l7_carrier_cases.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
members <- read.delim(file.path(out,"animals.tsv"))
w <- read.delim(file.path(out,"animal_dosage.tsv.gz"))
pairs <- read.delim(file.path(out,"pairwise_concordance.tsv"))
data.table::setDTthreads(1L)

# 1. The three RING1B mutants have the same break near the insertion.
# If they represented one sample, a scan counting three animals would
# overstate this local evidence. Check genome-wide fingerprints first.
ring <- paste0("Ring1Bmut",1:3)
ring_pairs <- subset(pairs,lib1 %in% ring & lib2 %in% ring)
print(ring_pairs[c("lib1","lib2","joint_confident_windows","nonB6_either","dose_discordant","disc_frac_of_nonB6")])
write_precise(ring_pairs,file.path(out,"ring_pair_discordance.tsv"))
linked <- subset(members,n_libraries>1L)
print(linked)
write_precise(linked,file.path(out,"linked_identity.tsv"))

# 2. Recover the five quoted Fisher tables using the labels and
# genotypes, then also ask how a minor ATACmut1 component should
# affect a binary carrier call at 57, 61 and 64 Mb.
labels <- subset(members,genotype %in% c("mut","ctrl"))
august <- labels$animal[labels$libraries %in% ring]
mixed <- labels$animal[labels$libraries=="ATACmut1"]
stopifnot(length(august)==3L,length(mixed)==1L)
fisher_case <- function(mb,case="as measured") {
  i <- which(w$chrom=="chr8" & w$mb==mb)
  stopifnot(length(i)==1L)
  v <- unlist(w[i,labels$animal],use.names=FALSE)
  if (case=="one August mutant") {
    stopifnot(all(v[labels$animal %in% august]==0))
    v[labels$animal %in% august[-1L]] <- NA_integer_
  }
  if (case=="mixture as noncarrier") v[labels$animal==mixed] <- 0L
  m <- v[labels$genotype=="mut"]
  c <- v[labels$genotype=="ctrl"]
  table <- rbind(mut=c(sum(m>0,na.rm=TRUE),sum(m==0,na.rm=TRUE)),
                 ctrl=c(sum(c>0,na.rm=TRUE),sum(c==0,na.rm=TRUE)))
  p <- fisher.test(table,alternative="two.sided")$p.value
  data.frame(chrom="chr8",mb,case,mut_carriers=table[1,1],n_mut=sum(table[1,]),
             ctrl_carriers=table[2,1],n_ctrl=sum(table[2,]),p)
}
examples <- c(57L,49L,34:36,69L,61L,64L)
observed <- do.call(rbind,lapply(examples,fisher_case))
single <- fisher_case(57L,"one August mutant")
sensitivity <- do.call(rbind,lapply(c(57L,61L,64L),fisher_case,case="mixture as noncarrier"))
cases <- rbind(observed,single,sensitivity)
print(cases)
write_precise(cases,file.path(out,"chr8_cases.tsv"))
cat("Each row is a separate nominal comparison. The 67i scan keeps all original calls. Saved in",out,"\n")
