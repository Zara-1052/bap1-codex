# 64_atac/section_64b3_annotation.R
# Are gains at promoters enriched relative to losses, to unchanged regions, or both?
# Unit    An annotated full peak or summit window in one reported run.
# Inputs  Both 64b workbook tables, with the laboratory ChIPseeker annotation.
# Outputs 64_atac/tables/{s6d_annotation_shares,s6d_tests,annotation_references}.tsv and annotations.tsv.gz.
# From research/R run   Rscript 64_atac/section_64b3_annotation.R

source("shared/precision.R")
folder <- "64_atac/tables"
reports <- readRDS(file.path(folder,"reports.rds"))
runs <- list(fullpeak=reports$workbook,summit=reports$summit)
data.table::setDTthreads(1L)

# 1. Retain the original annotation and each rule. The verifier's
# six groups put downstream sites together with the remainder.
# Both definitions combine the two untranslated regions.
assign_annotation <- function(d,run) {
  a <- d$annotation
  a[is.na(a)] <- ""
  label <- verification <- rep("other",nrow(d))
  for (name in c("Promoter","Intron","Exon","Downstream","Distal Intergenic")) {
    label[startsWith(a,name)] <- name
    if (name %in% c("Promoter","Intron","Exon")) verification[startsWith(a,name)] <- name
  }
  label[startsWith(a,"5' UTR") | startsWith(a,"3' UTR")] <- "UTR"
  verification[startsWith(a,"Distal")] <- "Distal"
  verification[grepl("UTR",a,fixed=TRUE)] <- "UTR"
  group <- with(d,ifelse(FDR<.05 & Fold>0,"up",ifelse(FDR<.05 & Fold<0,"down","not significant")))
  data.frame(run,rid=d$rid,interval=d$interval,annotation=d$annotation,label,verification,group)
}
tags <- do.call(rbind,Map(assign_annotation,runs,names(runs)))
write_precise(tags,file.path(folder,"annotations.tsv.gz"))
print(with(subset(tags,run=="fullpeak"),table(group,verification)))

# 2. The denominator is all annotated peaks within a direction.
# Compare both annotations with each group's complete complement.
shares <- tests <- list()
contrast <- function(d,g,reference,labels,run) {
  selected <- d$group==g
  background <- d$group==reference
  hit <- d$label %in% labels
  a <- sum(selected & hit)
  b <- sum(selected & !hit)
  c <- sum(background & hit)
  e <- sum(background & !hit)
  p <- stats::fisher.test(rbind(c(a,b),c(c,e)),alternative="two.sided")$p.value
  data.frame(run,group=g,reference,classes=paste(labels,collapse="+"),
    in_group=paste(a,a+b,sep="/"),pct_group=100*a/(a+b),
    in_not_sig=paste(c,c+e,sep="/"),pct_not_sig=100*c/(c+e),odds_ratio=a*e/(b*c),fisher_p=p)
}
for (id in names(runs)) {
  d <- subset(tags,run==id)
  grid <- table(group=d$group,annotation=d$label)
  cells <- as.data.frame(grid,stringsAsFactors=FALSE)
  cells <- cells[order(cells$group,cells$annotation,method="radix"),]
  total <- rowSums(grid)[cells$group]
  shares[[id]] <- data.frame(run=id,group=cells$group,n_group=as.integer(total),annotation=cells$annotation,
                             count=cells$Freq,pct=100*cells$Freq/as.numeric(total))
  intergenic <- c("Intron","Distal Intergenic")
  tests[[id]] <- rbind(contrast(d,"up","not significant","Promoter",id),
      contrast(d,"down","not significant",intergenic,id),
      contrast(d,"down","not significant","Promoter",id),
      contrast(d,"up","not significant",intergenic,id))
}
write_precise(do.call(rbind,shares),file.path(folder,"s6d_annotation_shares.tsv"))
reference <- do.call(rbind,tests)
print(reference)
write_precise(reference,file.path(folder,"s6d_tests.tsv"))

# 3. The up-versus-down promoter comparison is a different question.
# Check all four independent full-peak tests and use neutral column
# names because the comparator can now also be the loss class.
full <- subset(tags,run=="fullpeak")
other <- contrast(full,"up","down","Promoter","fullpeak")
repeated <- rbind(tests$fullpeak[c(1,2,4),],other)
names(repeated)[names(repeated)=="in_not_sig"] <- "in_reference"
names(repeated)[names(repeated)=="pct_not_sig"] <- "pct_reference"
print(repeated)
write_precise(repeated,file.path(folder,"annotation_references.tsv"))
cat("Saved workbook classifications and annotation comparisons to",folder,"\n")
