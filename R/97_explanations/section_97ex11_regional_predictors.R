# 97_explanations/section_97ex11_regional_predictors.R
# Do changes in total modified CG and 5hmCG share track the same measurements?
# Unit    One supported autosomal 25 kb region in mm10.
# Inputs  80e–f regional CpG means and chromatin, 45a library offsets,
#         97ex01 donor identities. Compare 80k, 85r08 and 96mc03.
# Outputs 97_explanations/tables/regional_{data.tsv.gz,correlations.tsv,
#         determinants.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex11_regional_predictors.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
regions <- as.data.frame(readRDS("80_discordance/tables/regional.rds"))
raw <- as.data.frame(readRDS("80_discordance/ordered/regional_chromatin.rds"))
pools <- subset(read.delim("45_acquisition/tables/libraries.tsv"),stage=="adult")
donors <- read.delim(file.path(out,"adult_contributors.tsv"))
width <- 25000L
minimum <- 10L
pilot_fields <- c("emseq_CC","emseq_CAC","wgbs_CC","wgbs_CAC")
support <- read.delim("80_discordance/tables/region_support.tsv.gz")

# 1. The original regional screen required a measured adult CAC
# change and at least ten shared CpGs after removing masked regions.
# Check that all pilot DNA contributors are separate from female pools.
pilot <- subset(donors,!is.na(pilot))
female <- subset(donors,sex=="F")
stopifnot(!length(intersect(pilot$tag,female$tag)),all(pilot$sex=="M"),
          setequal(female$evoC,pools$sample_id[pools$sex=="female"]))
selected <- regions %>% dplyr::select(chrom,start,end,exact_n,valid,all_CAC_diff,all_of(pilot_fields),
    adult_ub_response,adult_change,P13_change) %>%
    left_join(support[c("chrom","start","masked")],by=c("chrom","start"),relationship="one-to-one") %>%
    left_join(raw[c("chrom","start","adult_ub_raw")],by=c("chrom","start"),relationship="one-to-one") %>%
    mutate(eligible=!masked & exact_n>=minimum & is.finite(all_CAC_diff),
           pilot=eligible & complete.cases(pick(all_of(pilot_fields))))
stopifnot(all(selected$eligible==selected$valid),all(selected$end-selected$start==width))
print(count(selected,eligible,pilot))
print(head(filter(selected,eligible,!pilot)))

# 2. Each pool contributes a total percentage and the H share of its
# typed modification. Calculate this share before combining pools.
# T includes unresolved modification. Preserve library addition order
# so that ties in the rank comparison are unchanged.
pool_mean <- function(ix) {
  values <- lapply(ix,function(k) {
    h <- regions[[paste0("H",k)]]
    m <- regions[[paste0("M",k)]]
    data.frame(T=regions[[paste0("T",k)]],share=100*h/(m+h))
  })
  Reduce("+",values)/length(values)
}
control <- subset(pools,condition=="control")
mutant <- subset(pools,condition=="mutant")
adult <- pool_mean(mutant$offset)-pool_mean(control$offset)
females <- pool_mean(mutant$offset[mutant$sex=="female"])-pool_mean(control$offset[control$sex=="female"])
data <- selected %>% mutate(adult_T=adult$T,adult_share=adult$share,F_T=females$T,F_share=females$share)
write_precise(data,file.path(out,"regional_data.tsv.gz"))

# 3. The Pearson comparison uses male EM pilot and P13 Hi-C on one
# side and female evoC on the other. Require both pilot assays even
# though this particular pair of predictors uses EM and Hi-C only.
observations <- filter(data,pilot)
exposures <- c("emseq_CAC","P13_change")
outcomes <- c("F_T","F_share")
r <- cor(observations[exposures],observations[outcomes])
print(r)
# A single shared signal in fixed proportion to each outcome, with
# errors uncorrelated with both predictors, implies zero determinant.
determinant_at <- function(x) {
  z <- cor(x[exposures],x[outcomes])
  z[1,1]*z[2,2]-z[1,2]*z[2,1]
}
genomic <- bind_rows(lapply(paste0("chr",1:19),function(chr) {
  here <- observations$chrom==chr
  data.frame(chrom=chr,bins=sum(here),same=determinant_at(observations[here,]),
      omitted=determinant_at(observations[!here,]))
}))
genomic$estimate <- determinant_at(observations)
half <- qt(.975,18)*sqrt(18*mean((genomic$omitted-mean(genomic$omitted))^2))
genomic$lo <- genomic$estimate-half
genomic$hi <- genomic$estimate+half
print(head(genomic,3))
write_precise(genomic,file.path(out,"regional_determinants.tsv"))

# 4. The rank comparison uses all adult pools, adult compartment
# change and the change in within-library H2AK119ub percentile. Keep
# a separate predictor from logged fragment counts, averaged by date.
full <- filter(data,eligible)
u <- c("adult_ub_response","adult_ub_raw","adult_change","all_CAC_diff")
v <- c("adult_T","adult_share")
ranked <- cor(full[u],full[v],method="spearman")
print(ranked)
cells <- function(x,method,n) data.frame(method,regions=n,
       predictor=rep(rownames(x),times=ncol(x)),outcome=rep(colnames(x),each=nrow(x)),
       correlation=as.vector(x))
results <- bind_rows(cells(r,"Pearson",nrow(observations)),cells(ranked,"Spearman",nrow(full)))
write_precise(results,file.path(out,"regional_correlations.tsv"))
cat("Saved the different regions, rank and linear comparisons in",out,"\n")
