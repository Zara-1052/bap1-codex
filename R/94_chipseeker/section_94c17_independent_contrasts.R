# 94_chipseeker/section_94c17_independent_contrasts.R
# Does the promoter comparison change when read directly from the workbook?
# Unit    A tested peak on chr1–19 or chrX within one release and assay.
# Inputs  Original annotation, Fold and FDR retained by 94c15.
# Outputs 94_chipseeker/tables/{workbook_counts.tsv,workbook_effects.tsv,
#         workbook_chromosomes.rds,workbook_conditionals.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c17_independent_contrasts.R

source("94_chipseeker/workbook_measures.R")
ub <- "adult_H2AK119ub"
accessible <- "adult_ATAC"

# 1. In adult H2AK119ub, do more losses occur in promoters than would
# be expected from the tested background? Condition first on location,
# then on direction. These fractions have different denominators.
d <- peak_sample(ub)
x <- feature_distributions(d)
t <- x$counts$full
print(t)
print(c(loss_at_promoter=t["down","Promoter"]/sum(t[,"Promoter"]),
        promoter_among_losses=x$share$full["down","Promoter"]))
log_odds <- vapply(x$counts,raw_log_odds,numeric(1),direction="down")
ub_effect <- genomic_effect(ub,"logOR down at promoter (vs all other)",log_odds)
print(ub_effect[,1:5])

# 2. Retain every class, each feature, and the tested background.
# Rotating a peak between classes alters the denominator within its
# class. A statistic about all promoter peaks can remain unchanged.
releases <- counts <- conditional <- list()
for (label in later) {
  p <- peak_sample(label)
  set <- if (label==ub) x else feature_distributions(p)
  releases[[label]] <- set
  t <- set$counts$full
  for (direction in c(classes,"all")) {
    group <- if (direction=="all") colSums(t) else t[direction,]
    counts[[paste(label,direction)]] <- data.frame(label,cls=direction,cat=features,
         n=group,N=sum(group),pct=100*group/sum(group),row.names=NULL)
  }
  promoter <- p$cat=="Promoter"
  conditional[[label]] <- data.frame(label,n=nrow(p),promoter=sum(promoter),
       promoter_down=sum(promoter & p$cls=="down"),promoter_up=sum(promoter & p$cls=="up"),
       other=sum(!promoter),other_down=sum(!promoter & p$cls=="down"),
       promoter_negative=sum(p$Fold[promoter]<0),
       percent_negative=100*mean(p$Fold[promoter]<0))
}
category_counts <- do.call(rbind,counts)
location <- do.call(rbind,conditional)
print(subset(category_counts,cat=="Promoter" & label %in% c(ub,accessible)))
print(location)
write_precise(category_counts,file.path(table_dir,"workbook_counts.tsv"))
write_precise(location,file.path(table_dir,"workbook_conditionals.tsv"))
saveRDS(releases,file.path(table_dir,"workbook_chromosomes.rds"))

# 3. Compare the percentage of promoter peaks in classes of gains,
# losses or the remaining tests. Retain all genomic deletions. For
# mean Fold use every test at a given feature, irrespective of FDR.
difference <- function(label,feature,a,b) {
  values <- share_gap(releases[[label]]$share,feature,a,b)
  name <- if (feature=="ExonUTR") "exonUTR" else tolower(feature)
  genomic_effect(label,paste0(name," ",a,"-",b," (pts)"),values)
}
fold_mean <- function(label,feature,title=feature) {
  d <- peak_sample(label)
  q <- d[d$cat==feature,]
  estimate <- mean(q$Fold)
  omitted <- vapply(primary,function(ch) mean(q$Fold[q$seqnames!=ch]),numeric(1))
  genomic_effect(label,paste("mean Fold at",title),c(full=estimate,omitted))
}
ub_results <- rbind(ub_effect,
    difference(ub,"Promoter","down","unchanged"),
    difference(ub,"Promoter","up","unchanged"),
    difference(ub,"Promoter","down","up"),
    difference(ub,"Distal","up","unchanged"),
    difference(ub,"ExonUTR","down","unchanged"),fold_mean(ub,"Promoter","promoter"))
atac_odds <- vapply(releases[[accessible]]$counts,raw_log_odds,numeric(1),direction="up")
atac_results <- rbind(
    difference(accessible,"Promoter","up","unchanged"),
    difference(accessible,"Promoter","up","down"),
    genomic_effect(accessible,"logOR up at promoter (vs all other)",atac_odds),
    difference(accessible,"Distal","up","unchanged"),
    do.call(rbind,lapply(features,function(f) fold_mean(accessible,f))))
print(atac_results[,1:5])

# 4. H3K27ac losses may be relatively distal at both ages. For
# H3K27me3 ask how far the entire four-category distribution shifts.
acetyl <- rbind(difference("adult_H3K27ac","Distal","down","unchanged"),
       difference("P12_H3K27ac","Distal","down","unchanged"),
       difference("P12_H3K27ac","Promoter","up","down"))
methyl <- list()
for (label in c("adult_H3K27me3","P12_H3K27me3")) {
  shares <- releases[[label]]$share
  methyl[[label]] <- rbind(
      genomic_effect(label,"TV down vs unchanged (4 cats)",composition_gap(shares,"down","unchanged")),
      genomic_effect(label,"TV up vs unchanged (4 cats)",composition_gap(shares,"up","unchanged")),
      difference(label,"Intron","down","unchanged"),difference(label,"Promoter","down","unchanged"),
      difference(label,"Promoter","up","unchanged"))
}
results <- rbind(ub_results,atac_results,acetyl,do.call(rbind,methyl))
print(results[,1:5])
write_precise(results,file.path(table_dir,"workbook_effects.tsv"))
cat("Saved",nrow(results),"effects with twenty chromosome omissions in",table_dir,"\n")
