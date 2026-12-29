# 97_meeting/section_97mt03_cac_and_compartments.R
# Can nearby CAC and a long-range contact measurement distinguish
# an adult change in total modification from a change in 5hmCG share?
# Unit: one autosomal 25 kb interval, one vote per eligible interval.
# Inputs: 80f chromatin and pilot grid, 85r01 donor changes and identities.
# Outputs: tables/region_matrix.tsv, omitted.tsv, tail_bins.tsv,
# tail_signs.tsv and region_support.tsv. See 85r15 for the full figure.
# Working directory: research/R
# Rscript 97_meeting/section_97mt03_cac_and_compartments.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/regional_measurements.R")
out <- "97_meeting/tables"
donors <- read.delim(file.path(region_tables,"donors.tsv"))
x <- review_design(pilot=TRUE)
tail_cut <- 99
focus <- "chr1"

# 1. Adult pilot EM-seq measures protected CAC. The CG outcomes use
# female evoC pools. Keeping these specimens separate avoids using the
# same animals for both axes. The P13 Hi-C comparison is a third cohort.
male <- filter(donors,!is.na(pilot))
female <- filter(donors,sex_pool=="female")
stopifnot(all(male$sex_donor=="M"),!any(male$tag %in% female$tag))
print(count(male,condition_donor))
print(count(female,sample,batch_pool,condition_pool))
support <- data.frame(bins=nrow(x),width_kb=unique(x$end-x$start)/1000,
    pilot_controls=sum(male$condition_donor=="ctrl"),
    pilot_mutants=sum(male$condition_donor=="mut"),
    female_pools=n_distinct(female$sample),per_pool=unique(as.integer(table(female$sample))),
    batches=n_distinct(female$batch_pool))
stopifnot(nrow(support)==1L,!anyDuplicated(x[regional_keys]))
write_precise(support,file.path(out,"region_support.tsv"))

# 2. The plot shows grouped means, but the correlations compare individual
# regions. In each female batch use mutant minus control. A total includes
# untyped modified calls. Share is H/(H+M), determined inside each pool.
stopifnot(max(abs((x$F1_T+x$F2_T)/2-x$F_T))<1e-10,
          max(abs((x$F1_share+x$F2_share)/2-x$F_share))<1e-10)
a <- c("emseq_CAC","P13_change")
b <- c("F_T","F_share")
r <- cor(x[a],x[b],method="pearson")
print(r)
# A single factor with fixed loadings and errors unrelated to either
# predictor requires proportional columns. Their determinant must vanish.
contrast <- r[1,1]*r[2,2]-r[1,2]*r[2,1]
chromosomes <- unique(x$chrom)
omit <- bind_rows(lapply(chromosomes,function(chr) {
    other <- x[x$chrom!=chr,]
    data.frame(chrom=chr,omitted=sum(x$chrom==chr),determinant=det(cor(other[a],other[b])))
}))
m <- length(chromosomes)
se <- sqrt((m-1)*mean((omit$determinant-mean(omit$determinant))^2))
span <- qt(.975,m-1)*se
matrix_values <- data.frame(CAC_total=r[1,1],CAC_share=r[1,2],PC1_total=r[2,1],
    PC1_share=r[2,2],contrast,lower=contrast-span,upper=contrast+span)
print(matrix_values)
write_precise(matrix_values,file.path(out,"region_matrix.tsv"))
write_precise(omit,file.path(out,"omitted.tsv"))

# 3. A weak linear correlation can conceal a reversal. Use the high CAC
# tail selected after seeing the profile, respecting the original strict
# cutoff and averaging tied ranks. Compare signs inside the same interval.
ranked <- x %>%
    mutate(CAC_rank=100*rank(emseq_CAC,ties.method="average")/n(),
           upper=CAC_rank>tail_cut,
           joint=F_T>0 & F_share<0,
           both_batches=F1_T>0 & F1_share<0 & F2_T>0 & F2_share<0)
high <- ranked %>% filter(upper) %>%
    select(all_of(regional_keys),emseq_CAC,CAC_rank,F_M,F_H,F_T,F_share,joint,both_batches)
print(head(filter(high,chrom==focus)))
signs <- ranked %>% group_by(upper) %>%
    summarise(n=n(),joint=sum(joint),two=sum(both_batches),
        across(c(F_M,F_H,F_T,F_share),mean),.groups="drop") %>%
    mutate(untyped=F_T-F_M-F_H)
print(signs)
write_precise(high,file.path(out,"tail_bins.tsv"))
write_precise(signs,file.path(out,"tail_signs.tsv"))
cat("Saved the matrix, support, omissions and individual high-CAC bins in",out,"\n")
