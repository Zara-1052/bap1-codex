# 56_strand_audit/section_56sa08_signs.R
# Is the effect larger where another biochemical score agrees with DNMT3A?
# Unit: a weighted mean gap toward the A-favored strand, per score relationship and pair.
# Inputs: 56sa04 motifs and counts, 56sa05 score design.
# Outputs: tables/signs.tsv and sign_classes.tsv.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa08_signs.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/word_regression.R")
motifs <- readRDS(file.path(strand_tables,"motif_design.rds"))
x <- motifs$x
data <- load_groups()
groups <- c("gain","matched","loss")
cut <- 1e-9

# 1. These are direct directional means without regression. Exclude
# unorientable A words. Keep other-score ties as their own comparison.
classes <- results <- list()
for (other in features[-1]) {
  product <- x[,"A"]*x[,other]
  relationships <- list(agree=product>cut,oppose=product< -cut,tie=abs(x[,other])<=cut)
  for (name in names(relationships)) {
    keep <- relationships[[name]] & abs(x[,"A"])>cut
    if (!any(keep)) next
    classes[[paste(other,name)]] <- data.frame(enzyme=other,orientation=name,
         word=motifs$words[keep],signed_A=x[keep,"A"],signed_other=x[keep,other])
    for (group in groups) {
      pairs <- list()
      for (pair in 1:2) {
        z <- data[[paste(pair,group,sep="_")]]
        info <- data.frame(pair=as.character(pair),group,enzyme=other,orientation=name)
        gaps <- list()
        for (id in c("c","m")) {
          w <- z[[paste0(id,"both")]][,keep,drop=FALSE]
          mass <- rowSums(w)
          total <- as.vector(z[[paste0(id,"bothdiff")]][,keep,drop=FALSE]%*%sign(x[keep,"A"]))
          stopifnot(min(sum(mass)-mass)>0)
          gaps[[id]] <- 100*(sum(total)-c(0,total))/(sum(mass)-c(0,mass))
          info[[paste0(id,"_mass")]] <- sum(mass)
          info[[paste0(id,"_A")]] <- weighted.mean(abs(x[keep,"A"]),colSums(w))
          info[[paste0(id,"_other")]] <- weighted.mean(abs(x[keep,other]),colSums(w))
          info[[paste0(id,"_pp")]] <- gaps[[id]][1]
        }
        # 2. Subtract control within each pair before averaging.
        change <- gaps$m-gaps$c
        pairs[[pair]] <- change
        results[[length(results)+1L]] <- data.frame(info,genomic_summary(change))
      }
      results[[length(results)+1L]] <- data.frame(pair="mean",group,enzyme=other,orientation=name,
               genomic_summary((pairs[[1]]+pairs[[2]])/2))
    }
  }
}
report <- bind_rows(results)
print(filter(report,group=="gain",pair=="mean") %>% select(enzyme,orientation,estimate,lo,hi))
write_precise(report,file.path(strand_tables,"signs.tsv"))
write_precise(bind_rows(classes),file.path(strand_tables,"sign_classes.tsv"))
cat("Saved",nrow(report),"directional estimates in",strand_tables,"\n")
