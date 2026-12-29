# 85_region_review/section_85r08_proportional_change.R
# Can a single regional response in constant proportions describe both CG outcomes?
# Unit: an autosomal 25 kb bin on the common male pilot and female DNA grid.
# Inputs: 85r01 donor-specific changes, 80f PC1 and mark scores, 85r07 zero ties.
# Outputs: 85_region_review/tables/{response_rank,response_rank_chrom,
#          rank_zero_changes}.tsv and populations.tsv.gz
# Working directory: research/R
# Rscript 85_region_review/section_85r08_proportional_change.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/proportional_response.R")
d <- review_design(pilot=TRUE)
data.table::setDTthreads(1L)

# 1. If the two DNA changes have fixed loadings on one latent response,
# with errors uncorrelated with both predictors, their correlation
# columns should be proportional. A zero determinant is necessary.
# The two CG measurements themselves can have correlated errors.
a <- c("emseq_CAC","P13_change")
b <- c("F_T","F_share")
first <- cor(d[a],d[b])
print(first)
cat("Determinant",first[1,1]*first[2,2]-first[1,2]*first[2,1],"\n")

# 2. The baseline range was chosen after observing the marginal
# distributions. The male screen avoids female outcomes, but shares
# pilot donors. Alternatively use one female control for screening and
# the other batch for evaluation. Retain the full comparators too.
every <- rep(TRUE,nrow(d))
neighborhood <- paste(d$chrom,d$mb)
adequate <- ave(rep(1L,nrow(d)),neighborhood,FUN=sum)>=20
populations <- list(all=every,male_baseline=baseline_band(d,"M"),all=every,
            other_female_baseline=baseline_band(d,"F1"),all=every,
            other_female_baseline=baseline_band(d,"F2"),within_1Mb=adequate)
evaluated <- c("F","F","F2","F2","F1","F1","F")
membership <- bind_rows(lapply(seq_along(populations),function(i) {
  keep <- populations[[i]]
  data.frame(population=names(populations)[i],sex=evaluated[i],index=which(keep)-1L,d[keep,regional_keys])
}))
print(count(membership,population,sex))
write_precise(membership,file.path(region_tables,"populations.tsv.gz"))

# 3. Center within the same qualifying megabase only in the final
# sensitivity. Keep chromosome units intact for all omissions.
evaluate <- function(x) {
  runs <- lapply(seq_along(populations),function(i) {
    z <- x[populations[[i]], ]
    label <- names(populations)[i]
    if (label=="within_1Mb") {
      fields <- c(input_pairs,"F_T","F_share","F_H","F_M")
      z[fields] <- center_within(z[fields],paste(z$chrom,z$mb))
    }
    check_proportions(z,label,evaluated[i])
  })
  list(summary=bind_rows(lapply(runs,"[[","estimates")),blocks=bind_rows(lapply(runs,"[[","detail")))
}
historical <- evaluate(d)
print(historical$summary %>% filter(predictor1=="emseq_CAC",predictor2=="P13_change",
        second_outcome=="share") %>% select(population,female_CG,bins,r1_total,r1_second,
                                              r2_total,r2_second,det,genome_lo,genome_hi,positive_chrom))
write_precise(historical$summary,file.path(region_tables,"response_rank.tsv"))
write_precise(historical$blocks,file.path(region_tables,"response_rank_chrom.tsv"))

# 4. Repeat the same scores after replacing the established numerical
# ties. Only the tests involving a local RNA change can be affected.
adjusted <- evaluate(remove_artificial_signs(d))
id <- c("population","female_CG","predictor1","predictor2","second_outcome")
stopifnot(identical(adjusted$summary[id],historical$summary[id]))
impact <- data.frame(historical$summary[id],original=historical$summary$det,corrected=adjusted$summary$det,
    change=adjusted$summary$det-historical$summary$det,lo=adjusted$summary$genome_lo,hi=adjusted$summary$genome_hi,
    direction_changed=sign(adjusted$summary$det)!=sign(historical$summary$det),
    interval_changed=(adjusted$summary$genome_lo>0)!=(historical$summary$genome_lo>0) |
                     (adjusted$summary$genome_hi<0)!=(historical$summary$genome_hi<0))
print(impact[which.max(abs(impact$change)), ])
write_precise(impact,file.path(region_tables,"rank_zero_changes.tsv"))
cat(nrow(historical$summary),"cross-correlations and",nrow(historical$blocks),"chromosome results in",region_tables,"\n")
