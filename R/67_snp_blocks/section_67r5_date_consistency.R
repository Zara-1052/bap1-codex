# 67_snp_blocks/section_67r5_date_consistency.R
# Do independent collections agree beyond chromosome, sex or assay-strength differences?
# Unit    A supported megabase in a pooled mutant-minus-control map for one collection date.
# Inputs  67r4 masked and unmasked maps, 22 date effects and 26 regional maps.
# Outputs 67_snp_blocks/redteam/claim3_{amplitude_by_date,date_correlations,chr8_chr14_ub_map,sex_partitions}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67r5_date_consistency.R

source("shared/precision.R")
source("67_snp_blocks/review_maps.R")
out <- "67_snp_blocks/redteam"
data.table::setDTthreads(1L)
masked <- read_review(file.path(out,"quiet_masked.tsv.gz"))
unmasked <- read_review(file.path(out,"unexcluded.tsv.gz"))
support <- read_review(file.path(out,"band_support.tsv.gz"))
calendar <- subset(read_review(file.path(out,"map_libraries.tsv")),mark=="H2AK119ubLate")
effects <- subset(read_review("22_ubiquitin/tables/date_effects.tsv"),mark=="H2AK119ubLate")
input <- read_review("26_background/tables/maps/regional_maps_1mb_by_date.tsv.gz")
independent <- investigator_map(input,"H2AK119ubLate")
independent <- independent[complete.cases(independent),]
dates <- names(masked)[-(1:2)]
sex <- vapply(dates,function(day) unique(calendar$sex[calendar$date==day]),"")
female <- dates[sex=="female"]
male <- dates[sex=="male"]
stopifnot(length(female)==2L,length(male)==2L,setequal(mb_key(masked),mb_key(independent)))

# 1. The mask removes some neighborhoods of direct interest. Inspect
# the original unmasked comparison first. The summaries include both
# specified endpoint megabases, e.g. 30 to 42 covers [30,43) Mb.
unmasked$mean <- rowMeans(unmasked[dates])
unmasked$quiet_bp <- join_map(unmasked,support)$quiet_bp
local <- subset(unmasked,(chrom=="chr8" & mb>=20 & mb<=60) | (chrom=="chr14" & mb>=20 & mb<=45))
write_precise(map_digits(local,3L),file.path(out,"claim3_chr8_chr14_ub_map.tsv"))
target <- data.frame(chrom=paste0("chr",c(8,8,8,8,8,14)),start=c(30,43,49,50,20,26),end=c(43,50,50,61,30,37))
spread <- sd(unmasked$mean)
summary <- do.call(rbind,lapply(seq_len(nrow(target)),function(i) {
  region <- target[i,]
  use <- subset(unmasked,chrom==region$chrom & mb>=region$start & mb<region$end)
  data.frame(region,n=nrow(use),mean=mean(use$mean),scaled=mean(use$mean)/spread,
             as.list(colMeans(use[dates])),check.names=FALSE)
}))
print(summary)
write_precise(summary,file.path(out,"unmasked_regions.tsv"))

# 2. Check both the exact chromosomal keys and the change on omitting
# the two chromosomes carrying the Cre insertion and Bap1.
raw <- as.matrix(masked[dates])
reference <- as.matrix(join_map(masked,independent)[dates])
difference <- abs(raw-reference)
reproduction <- data.frame(date=dates,n=nrow(raw),r=diag(cor(raw,reference)),max_error=apply(difference,2,max))
print(reproduction)
write_precise(reproduction,file.path(out,"masked_comparison.tsv"))
keep <- !masked$chrom %in% c("chr8","chr14")
pairs <- combn(dates,2L,simplify=FALSE)
stability <- do.call(rbind,lapply(pairs,function(pair) {
  a <- pair[1]
  b <- pair[2]
  data.frame(a,b,r_all=map_cor(raw[,a],raw[,b]),r_drop_chr8_chr14=map_cor(raw[keep,a],raw[keep,b]),
             same_sex=sex[a]==sex[b],row.names=NULL)
}))
print(stability)
write_precise(stability,file.path(out,"claim3_date_correlations.tsv"))
genotype <- rowMeans(raw)
averaged <- ave(genotype,masked$chrom,FUN=mean)
cat("Variance share of chromosome means",var(averaged)/var(genotype),"\n")
chromosome_means <- aggregate(genotype,list(chrom=masked$chrom),mean)
print(chromosome_means)
write_precise(chromosome_means,file.path(out,"chromosome_means.tsv"))

# 3. Estimate the amplitude of each date by regressing its map on
# the mean of the other three. The independent map is used for the
# follow-up residuals just as in the archived comparison.
slopes <- list()
residual <- reference
for (day in dates) {
  peers <- setdiff(dates,day)
  design <- cbind(1,rowMeans(raw[,peers]))
  model <- lm.fit(design,raw[,day])
  predictor <- rowMeans(reference[,peers])
  followup <- lm.fit(cbind(1,predictor),reference[,day])
  residual[,day] <- followup$residuals
  obs <- effects[effects$date==day,]
  stopifnot(nrow(obs)==1L)
  slopes[[day]] <- data.frame(date=day,slope_on_loo_mean=unname(model$coefficients[2]),
     active_effect=obs$active,quiet_effect=obs$quiet,me3_only=obs$me3_only)
  cat(day,"amplitude",model$coefficients[2],"on 26 input",followup$coefficients[2],"\n")
}
write_precise(do.call(rbind,slopes),file.path(out,"claim3_amplitude_by_date.tsv"))
write_precise(data.frame(masked[1:2],residual,check.names=FALSE),file.path(out,"amplitude_residuals.tsv.gz"))

# 4. Compare female-minus-male maps under both disjoint pairings.
# The other two partitions combine each female date with a male date.
# Removing chromosome means is a separate sensitivity.
within_chr <- function(x) x-ave(x,masked$chrom,FUN=mean)
split <- within <- list()
for (a in pairs) {
  if (!dates[1] %in% a) next
  b <- setdiff(dates,a)
  label <- paste(paste(a,collapse="+"),"vs",paste(b,collapse="+"))
  within[[label]] <- data.frame(partition=label,
    r=cor(within_chr(rowMeans(raw[,a])),within_chr(rowMeans(raw[,b]))))
  for (name in c("raw","amplitude-removed")) {
    x <- if (name=="raw") reference else residual
    r1 <- cor(x[,a[1]]-x[,b[1]],x[,a[2]]-x[,b[2]])
    r2 <- cor(x[,a[1]]-x[,b[2]],x[,a[2]]-x[,b[1]])
    split[[paste(name,label)]] <- data.frame(partition=label,is_sex=length(unique(sex[a]))==1L,
      maps=name,r_pairing1=r1,r_pairing2=r2,mean_r=(r1+r2)/2)
  }
}
print(do.call(rbind,split))
write_precise(do.call(rbind,split),file.path(out,"claim3_sex_partitions.tsv"))
write_precise(do.call(rbind,within),file.path(out,"within_chromosome.tsv"))
sex_map <- function(x) rowMeans(x[,female])-rowMeans(x[,male])
comparisons <- data.frame(masked[1:2],genotype,sex=sex_map(raw),residual=sex_map(residual))
comparisons$raw_rank <- rank(comparisons$sex)
comparisons$residual_rank <- rank(comparisons$residual)
print(sapply(comparisons[c("genotype","sex","residual")],sd))
cat("Sex vs genotype correlation",cor(comparisons$sex,comparisons$genotype),"\n")
for (field in c("sex","residual")) {
  order <- order(comparisons[[field]])
  n <- if (field=="sex") 8L else 10L
  print(comparisons[c(head(order,n),tail(order,n)),c("chrom","mb",field)])
}
write_precise(comparisons,file.path(out,"sex_extremes.tsv.gz"))
cat("Saved all date comparisons and sex diagnostics in",out,"\n")
