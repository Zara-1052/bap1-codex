# 67_snp_blocks/section_67q2_genetic_distance.R
# How close are the fingerprint-linked libraries on independent carrier calls?
# Unit    One pair of libraries across jointly scored autosomal windows.
# Inputs  67q window calls, 67h inferred animals and 67b genotype labels.
# Outputs 67_snp_blocks/genome/{historical,ratio}/{linked.tsv,pairwise_identity_mine.tsv,carrier_matrix.rds}.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67q2_genetic_distance.R

source("shared/precision.R")
source("shared/formats.R")
out <- Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
animals <- read.delim("67_snp_blocks/tables/animals.tsv")
multiple <- subset(animals,n_libraries>1L)
np <- reticulate::import("numpy",convert=FALSE)
data.table::setDTthreads(1L)

# 1. Ambiguous calls do not supply evidence for either class here.
# The denominator for discordance includes a window only if both
# libraries are measured and at least one is a carrier.
distance <- function(x,a,b) {
  joint <- !is.na(x[,a]) & !is.na(x[,b])
  carrier <- x[joint,a] | x[joint,b]
  disagreement <- x[joint,a]!=x[joint,b]
  data.frame(lib1=a,lib2=b,joint=sum(joint),carrier_either=sum(carrier),discordant=sum(disagreement))
}
key <- function(x) paste(x$chrom,x$mb,sep=":")
for (version in c("historical","ratio")) {
  directory <- file.path(out,version)
  windows <- read.delim(file.path(directory,"genome_window_calls.tsv.gz"))
  d <- subset(windows,call %in% c("B6","carrier"))
  loci <- unique(d[c("chrom","mb")])
  loci <- loci[order(loci$chrom,loci$mb,method="radix"),]
  ids <- sort(unique(d$lib),method="radix")
  called <- matrix(NA,nrow(loci),length(ids),dimnames=list(key(loci),ids))
  called[cbind(match(key(d),key(loci)),match(d$lib,ids))] <- d$call=="carrier"
  saveRDS(called,file.path(directory,"carrier_matrix.rds"))
  print(distance(called,"H2AK119ubLateCtrl3","RNAseqLateCtrl6"))

  # 2. Keep all pairs inside each proposed animal, even if few
  # windows are measured. The larger screen excludes pairs with
  # fewer than 20 jointly measured carrier-either observations.
  groups <- lapply(seq_len(nrow(multiple)),function(i) {
    links <- strsplit(multiple$libraries[i],",",fixed=TRUE)[[1]]
    pairs <- combn(links,2L,simplify=FALSE)
    do.call(rbind,lapply(pairs,function(p)
      data.frame(animal=multiple$animal[i],distance(called,p[1],p[2]))))
  })
  linked <- do.call(rbind,groups)
  print(linked)
  write_precise(linked,file.path(directory,"linked.tsv"))
  pairs <- combn(ids,2L,simplify=FALSE)
  evidence <- do.call(rbind,lapply(pairs,function(p) distance(called,p[1],p[2])))
  evidence$tested <- evidence$carrier_either>=20L
  write_precise(evidence,file.path(directory,"pair_depth.tsv"))
  accepted <- subset(evidence,tested,select=c(lib1,lib2,carrier_either,discordant))
  accepted$frac <- with(accepted,discordant/carrier_either)
  accepted$gt1 <- libraries$genotype[match(accepted$lib1,libraries$lib)]
  accepted$gt2 <- libraries$genotype[match(accepted$lib2,libraries$lib)]

  # 3. Preserve the exact tied presentation order of the archived
  # report. Report cross-genotype pairs with low discordance as
  # possible relatives. They do not change the 67h assignments.
  i <- as.integer(reticulate::py_to_r(np$argsort(accepted$frac,kind="quicksort")))+1L
  ranking <- accepted[i,]
  print(subset(ranking,gt1!=gt2 & frac<=.15))
  write_precise(ranking,file.path(directory,"pairwise_identity_mine.tsv"))
  cat(version,nrow(accepted),"eligible library comparisons saved to",directory,"\n")
}
