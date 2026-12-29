# 94_chipseeker/section_94c08_continuous_effects.R
# Do promoter peaks have larger signed shifts even where gains are relatively infrequent?
# Unit    A tested peak, including those below the significance threshold.
# Inputs  All 94c05 labeled intervals and 94c01 group concentrations.
# Outputs 94_chipseeker/tables/{fold_by_category.tsv,fold_deletions.tsv,
#         concentration_comparison.tsv,concentration_disagreements.tsv.gz}.
# From research/R run
# Rscript 94_chipseeker/section_94c08_continuous_effects.R

source("94_chipseeker/population.R")
example <- subset(specifications,label=="adult_ATAC" & geometry=="lab_summit" &
                   tss==1000L & filter=="primary")
atac <- population(example)
promoter <- subset(atac,coarse=="Promoter")
print(with(promoter,table(cls,negative=Fold<0)))
print(c(mean=mean(promoter$Fold),median=median(promoter$Fold)))

# 1. Estimate both the average log2 change and the fraction below
# zero. Delete only chromosomes contributing to the feature. Different
# features can have different numbers of chromosomes.
effect <- function(d,category) {
  x <- d[d$coarse==category,]
  by_chr <- rowsum(cbind(value=x$Fold,n=1,negative=as.numeric(x$Fold<0)),x$chr)
  total <- colSums(by_chr)
  remaining <- sweep(-by_chr,2,total,"+")
  means <- remaining[,"value"]/remaining[,"n"]
  negative <- remaining[,"negative"]/remaining[,"n"]
  a <- chrom_interval(unname(total["value"]/total["n"]),means)
  b <- chrom_interval(unname(total["negative"]/total["n"]),negative)
  estimate <- data.frame(category,n=nrow(x),mean_Fold=a[1],mean_lo=a[2],mean_hi=a[3],
           frac_Fold_negative=b[1],neg_lo=b[2],neg_hi=b[3],median_Fold=median(x$Fold),row.names=NULL)
  deletes <- data.frame(bins="coarse",category,statistic=c("mean_Fold","frac_Fold_negative"),
                        rbind(means,negative),row.names=NULL,check.names=FALSE)
  list(estimate=estimate,draws=deletes)
}
print(effect(atac,"Promoter")$estimate)

# 2. Apply the same summary across the complete annotation grid.
# The inputs in 94c05 remain linked by UID. Widths and promoters are
# changed without refitting the original count models.
groups <- draws <- alternatives <- switches <- list()
for (k in seq_len(nrow(specifications))) {
  meta <- specifications[k,]
  d <- population(meta)
  id <- comparison_id(meta)
  for (category in sort(unique(d$coarse))) {
    item <- effect(d,category)
    label <- paste(id,category)
    groups[[label]] <- data.frame(meta[comparison_fields],item$estimate,row.names=NULL)
    draws[[label]] <- data.frame(meta[comparison_fields],item$draws,row.names=NULL)
  }
  # 3. The workbook review described Fold as a direct concentration
  # subtraction. Compare those quantities before relying on that equality.
  # Here the assay-specific group names are explicit in the source.
  if (meta$geometry=="lab_summit" && meta$tss==1000L && meta$filter=="primary") {
    book <- read_assay("B",meta$label)
    i <- d$row+1L
    stopifnot(identical(as.numeric(book$Fold[i]),as.numeric(d$Fold)))
    d$concentration <- book$Conc_mut[i]-book$Conc_ctrl[i]
    d$sign_switch <- sign(d$Fold)!=sign(d$concentration)
    switches[[id]] <- d[d$sign_switch,c("label","row","chr","start","end","Fold","FDR","concentration","coarse")]
    alternatives[[id]] <- do.call(rbind,lapply(coarse_levels,function(category) {
       x <- d[d$coarse==category,]
       data.frame(label=meta$label,category,n=nrow(x),sign_changes=sum(x$sign_switch),
          called_sign_changes=sum(x$sign_switch & x$FDR<threshold),
          mean_reported=mean(x$Fold),mean_concentration=mean(x$concentration),
          negative_reported=mean(x$Fold<0),negative_concentration=mean(x$concentration<0))
    }))
  }
}
results <- data.table::rbindlist(groups)
omitted <- data.table::rbindlist(draws,use.names=TRUE,fill=TRUE)
comparison <- do.call(rbind,alternatives)
print(subset(comparison,label=="adult_ATAC"))
write_precise(results,file.path(table_dir,"fold_by_category.tsv"))
write_precise(omitted,file.path(table_dir,"fold_deletions.tsv"))
write_precise(comparison,file.path(table_dir,"concentration_comparison.tsv"))
write_precise(do.call(rbind,switches),file.path(table_dir,"concentration_disagreements.tsv.gz"))
cat("Saved",nrow(results),"category effects and all omission estimates in",table_dir,"\n")
