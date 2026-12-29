# 67_snp_blocks/section_67l3_focus_regions.R
# Which libraries carry the chr8 linked segments or a non-B6 segment at Bap1?
# Unit    One assay library and specified interval of 1 Mb windows.
# Inputs  67h dosage, 67b library names, 28 competitive vector-mate counts.
# Outputs 67_snp_blocks/tables/{focus_chr8_chr14,regional_dose,identity_summary,mutant_noncarriers}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67l3_focus_regions.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
ancestry <- readRDS(file.path(out,"library_windows.rds"))
members <- read.delim(file.path(out,"animals.tsv"))
count_path <- "28_spike/tables/competitive/connected/expansion/vector_local_mates.tsv"
vectors <- read.delim(count_path,check.names=FALSE)
data.table::setDTthreads(1L)

# 1. A direct Cre read-pair measurement exists only for the spike
# subsamples in chapter 28. Zero observed pairs and no assay differ.
cre <- subset(vectors,element=="P1_cre" & filter=="aligned50")
stopifnot(nrow(cre)==1L)
sample <- libraries$lib
pairs <- as.numeric(unlist(cre[1,setdiff(names(cre),c("element","filter")),drop=FALSE])[sample])
print(table(assay=libraries$assay,measured=!is.na(pairs)))
focus <- with(libraries,data.frame(lib,assay,genotype,date=collection_date,sex,cre_pairs_spike=pairs))
regions <- data.frame(name=c("chr8_30_43","chr8_49_creins","chr8_64_72","chr14_31_bap1","chr14_26_36"),
  chrom=c("chr8","chr8","chr8","chr14","chr14"),start=c(30L,49L,64L,31L,26L),end=c(43L,50L,72L,32L,36L))

# 2. Average only the windows reaching the ten-read criterion. The
# first interval follows the original lab exclusion [30,43), which
# differs from the broader linked segments inferred by the scan.
regional <- list()
for (i in seq_len(nrow(regions))) {
  area <- regions[i,]
  keep <- with(ancestry$keys,chrom==area$chrom & mb>=area$start & mb<area$end)
  d <- ancestry$dose[keep,sample,drop=FALSE]
  n <- colSums(!is.na(d))
  mean <- colMeans(d,na.rm=TRUE)
  mean[n==0] <- NA_real_
  h <- colSums(d==2L,na.rm=TRUE)
  regional[[i]] <- data.frame(area[rep(1L,length(sample)),],lib=sample,measured=n,mean_dose=mean,
                               nonB6=colSums(d>0,na.rm=TRUE),hom=h,row.names=NULL)
  focus[[paste0(area$name,"_mean_dose")]] <- mean
  focus[[paste0(area$name,"_hom_windows")]] <- as.integer(h)
  focus[[paste0(area$name,"_windows")]] <- as.integer(n)
}
long <- do.call(rbind,regional)
print(subset(focus,lib %in% c("H2AK119ubLateCtrl3","RNAseqLateCtrl6","ATACmut1","Ring1Bmut1")))
write_precise(focus,file.path(out,"focus_chr8_chr14.tsv"))
write_precise(long,file.path(out,"regional_dose.tsv"))

# 3. Check genetic matches against genotype and collection metadata
# before treating multiple libraries from one animal as independent.
matched <- subset(read.delim(file.path(out,"pairwise_concordance.tsv")),genetic_match)
j <- match(matched$lib1,sample)
k <- match(matched$lib2,sample)
matched$cross_genotype <- libraries$genotype[j]!=libraries$genotype[k]
matched$first_date <- libraries$collection_date[j]
matched$second_date <- libraries$collection_date[k]
print(with(matched,table(metadata_compatible,cross_genotype)))
write_precise(matched,file.path(out,"identity_summary.tsv"))

# 4. List *all* discordant and missing mutant observations inside
# the span. The initial report highlighted 49, 50, 57, 61, 64 and
# 68, which hides the local return of non-B6 calls in 67l2.
consensus <- read.delim(file.path(out,"animal_dosage.tsv.gz"))
mutants <- subset(members,genotype=="mut")
mutant_rows <- lapply(49:68,function(mb) {
  i <- which(consensus$chrom=="chr8" & consensus$mb==mb)
  x <- if (length(i)) as.numeric(consensus[i,mutants$animal,drop=TRUE]) else rep(NA_integer_,nrow(mutants))
  data.frame(mb,carriers=sum(x>0,na.rm=TRUE),missing=sum(is.na(x)),
    noncarriers=paste(mutants$libraries[which(x==0)],collapse=";"),
    unmeasured=paste(mutants$libraries[is.na(x)],collapse=";"))
})
noncarriers <- do.call(rbind,mutant_rows)
print(noncarriers[c("mb","carriers","missing","noncarriers")])
write_precise(noncarriers,file.path(out,"mutant_noncarriers.tsv"))
cat("Saved",nrow(long),"library-region measurements in",out,"\n")
