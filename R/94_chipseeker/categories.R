# 94_chipseeker/categories.R
# Distal includes the downstream class only for the four-category
# display. The width models use Distal Intergenic alone.
fine_levels <- c("Promoter","5' UTR","3' UTR","1st Exon","Other Exon","1st Intron",
                 "Other Intron","Downstream","Distal Intergenic")
four_groups <- setNames(c("Promoter",rep("Exon/UTR",4L),rep("Intron",2L),
                             rep("Downstream/Intergenic",2L)),fine_levels)
coarse_levels <- sort(unique(four_groups),method="radix")
top_name <- function(annotation) sub(" \\(.*","",annotation)
fine_name <- function(annotation) {
  feature <- top_name(annotation)
  group <- feature
  exon <- feature=="Exon"
  intron <- feature=="Intron"
  group[which(exon)] <- ifelse(grepl("exon 1 of",annotation[which(exon)]),"1st Exon","Other Exon")
  group[which(intron)] <- ifelse(grepl("intron 1 of",annotation[which(intron)]),"1st Intron","Other Intron")
  group[!group %in% fine_levels] <- "NA"
  group
}
annotation_path <- function(id,tss) file.path(annotation_dir,paste0(id,"_",tss,".rds"))
labeled_path <- function(id,tss) file.path(table_dir,"labeled",paste0(id,"_",tss,".rds"))
