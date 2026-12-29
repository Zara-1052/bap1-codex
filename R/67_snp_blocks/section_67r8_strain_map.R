# 67_snp_blocks/section_67r8_strain_map.R
# Does a date with stronger mismatch excess have a larger departure from the quiet chromatin map?
# Unit    One 1 Mb bin and date, using the H2AK119ub libraries with both kinds of evidence.
# Inputs  67r3 rounded observed/expected mismatches, 67r4 counts and 26 quiet maps.
# Outputs 67_snp_blocks/redteam/{haplotype_vs_map,band_means,quality_effects}.tsv and per-date lag tables.
# From research/R run   Rscript 67_snp_blocks/section_67r8_strain_map.R

source("shared/precision.R")
source("67_snp_blocks/review_maps.R")
out <- "67_snp_blocks/redteam"
data.table::setDTthreads(1L)
libraries <- subset(read_review(file.path(out,"map_libraries.tsv")),mark=="H2AK119ubLate")
profile <- read_review(file.path(out,"haplotype_oe_by_library.tsv.gz"))
mismatch <- read_review(file.path(out,"claim3_mismatch_by_mb.tsv.gz"))
investigator <- read_review("26_background/tables/maps/regional_maps_1mb_by_date.tsv.gz")
ub <- investigator_map(investigator,"H2AK119ubLate")
ub <- ub[complete.cases(ub),]
dates <- names(ub)[-(1:2)]

# 1. Compare mean H2AK119ub changes in the preselected chromosome
# neighborhoods. The listed right boundaries are excluded.
regions <- data.frame(chrom=paste0("chr",c(8,8,8,14,5,1,7)),
  start=c(30,50,64,85,66,51,82),end=c(43,64,72,100,152,158,116))
bands <- do.call(rbind,lapply(seq_len(nrow(regions)),function(i) {
  b <- regions[i,]
  selected <- ub$chrom==b$chrom & ub$mb>=b$start & ub$mb<b$end
  values <- colMeans(ub[selected,dates])
  data.frame(b,n=sum(selected),as.list(values),mean=mean(values),check.names=FALSE)
}))
print(bands)
write_precise(bands,file.path(out,"band_means.tsv"))

# 2. In the initial 21-library mismatch survey the first date had no
# available control. In July only mutant 4 had mismatch data. Keep all
# assayed dates in the chromatin reference when holding a date out.
matched <- libraries$public_name %in% names(profile)
print(libraries[c("public_name","genotype","date")][!matched,])
results <- list()
for (day in dates) {
  part <- libraries[libraries$date==day & matched,]
  cases <- part$public_name[part$genotype=="mut"]
  controls <- part$public_name[part$genotype=="ctrl"]
  if (!length(cases) || !length(controls)) next
  dosage <- rowMeans(profile[cases],na.rm=TRUE)-rowMeans(profile[controls],na.rm=TRUE)
  map <- join_map(profile,ub)
  deviation <- map[[day]]-rowMeans(map[setdiff(dates,day)])
  joint <- data.frame(profile[1:2],dos=dosage,dev=deviation)
  joint <- joint[complete.cases(joint),]
  write_precise(joint,file.path(out,paste0("lag_",day,".tsv.gz")))
  large <- subset(joint,abs(dos)>=5)
  result <- data.frame(date=day,n_bins=nrow(joint),spearman_all=cor(joint$dos,joint$dev,method="spearman"),
    n_big=nrow(large),mean_dev_mut_more_nonB6=mean(large$dev[large$dos>0]),n_mut_more=sum(large$dos>0),
    mean_dev_ctrl_more_nonB6=mean(large$dev[large$dos<0]),n_ctrl_more=sum(large$dos<0),sd_dev_all=sd(joint$dev))
  names(result)[4] <- "n_bins_|dosage_diff|>=5"
  results[[day]] <- result
}
print(do.call(rbind,results))
write_precise(do.call(rbind,results),file.path(out,"haplotype_vs_map.tsv"))

# 3. A distinct comparison uses the pooled mismatch excess and
# the masked H2AK119ub map. Check chr8 omission separately.
means <- read_review(file.path(out,"other_maps.tsv.gz"))
regional <- join_map(means,mismatch)$diff_excess_per_kb
keep <- is.finite(regional)
association <- do.call(rbind,lapply(c(FALSE,TRUE),function(drop8) {
  ok <- keep & (!drop8 | means$chrom!="chr8")
  data.frame(drop8,n=sum(ok),r=cor(regional[ok],means$ub[ok]))
}))
print(association)
write_precise(association,file.path(out,"pooled_association.tsv"))

# 4. Changing which duplicate supplies the MAPQ label affects a
# covariate. The high-quality templates and the primary response stay
# fixed. Inspect which low-quality ranks and matched estimates change.
alternate <- file.path(out,"best_quality")
impact <- function(name,fields) {
  a <- read_review(file.path(out,name))
  b <- read_review(file.path(alternate,name))
  keys <- names(a)[!vapply(a,is.numeric,TRUE)]
  stopifnot(identical(a[keys],b[keys]),nrow(a)==nrow(b))
  do.call(rbind,lapply(fields,function(field) {
    x <- a[[field]]
    y <- b[[field]]
    data.frame(file=name,measure=field,n=length(x),changed=sum(x!=y),
      mean_shift=mean(y-x),largest_shift=max(abs(y-x)),sign_switch=sum(sign(x)!=sign(y)))
  }))
}
effects <- rbind(impact("other_maps.tsv.gz",c("ub","ac","me1","k4","lowq_frac","cnv_proxy")),
                 impact("whole.tsv.gz",c("whole_readable","whole_any","decile")),
                 impact("claim3_background_model.tsv",c("R2_a","R2_b","r_resid","resid_sd")),
                 impact("claim3_tail_other_marks.tsv",c("tail_mean","matched_ref","excess")))
print(effects)
write_precise(effects,file.path(out,"quality_effects.tsv"))
cat("Saved comparisons across",length(results),"dates with mismatch controls in",out,"\n")
